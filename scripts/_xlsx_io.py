"""Read Excel (.xlsx) worksheets with openpyxl when available, or stdlib zipfile+XML fallback."""
from pathlib import Path
import xml.etree.ElementTree as ET
import zipfile

_MAIN_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
_REL_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
_NS = {"m": _MAIN_NS, "r": _REL_NS}


def _col_index(cell_ref: str) -> int:
    idx = 0
    for ch in cell_ref:
        if ch.isalpha():
            idx = idx * 26 + (ord(ch.upper()) - ord("A") + 1)
        else:
            break
    return idx - 1


def _parse_scalar(text: str, cell_type: str | None):
    if cell_type == "b":
        return text == "1"
    if cell_type in {"s", "str", "inlineStr"}:
        return text
    if text == "":
        return None
    try:
        iv = int(text)
        if str(iv) == text:
            return iv
    except ValueError:
        pass
    try:
        return float(text)
    except ValueError:
        return text


def iter_xlsx_dicts(path: Path, sheet_name: str | None = None):
    """Yield row dicts from an .xlsx sheet using openpyxl if installed, else stdlib XML."""
    try:
        from openpyxl import load_workbook  # type: ignore
    except ImportError:
        load_workbook = None

    if load_workbook is not None:
        wb = load_workbook(path, read_only=True, data_only=True)
        try:
            ws = wb[sheet_name] if sheet_name else wb.active
            rows = iter(ws.values)
            header = [str(c) if c is not None else "" for c in next(rows)]
            for values in rows:
                yield dict(zip(header, values))
        finally:
            wb.close()
        return

    with zipfile.ZipFile(path) as zf:
        shared = []
        if "xl/sharedStrings.xml" in zf.namelist():
            sroot = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in sroot.findall("m:si", _NS):
                shared.append("".join(t.text or "" for t in si.iter(f"{{{_MAIN_NS}}}t")))

        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rel_map = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        sheets = wb.findall(".//m:sheet", _NS)
        chosen = None
        if sheet_name is None:
            chosen = sheets[0]
        else:
            for sh in sheets:
                if sh.attrib["name"] == sheet_name:
                    chosen = sh
                    break
        if chosen is None:
            raise ValueError(f"Worksheet {sheet_name!r} not found in {path}")
        rid = chosen.attrib[f"{{{_REL_NS}}}id"]
        target = rel_map[rid].lstrip("/")
        if not target.startswith("xl/"):
            target = "xl/" + target

        header = None
        with zf.open(target) as stream:
            for _, elem in ET.iterparse(stream, events=("end",)):
                if elem.tag != f"{{{_MAIN_NS}}}row":
                    continue
                row_vals = {}
                max_col = -1
                for cell in elem.findall("m:c", _NS):
                    cidx = _col_index(cell.attrib.get("r", "A1"))
                    if cidx > max_col:
                        max_col = cidx
                    ctype = cell.attrib.get("t")
                    v = cell.find("m:v", _NS)
                    if v is None:
                        is_el = cell.find("m:is", _NS)
                        if is_el is not None:
                            val = "".join(t.text or "" for t in is_el.iter(f"{{{_MAIN_NS}}}t"))
                        else:
                            val = None
                    elif ctype == "s":
                        val = shared[int(v.text)]
                    else:
                        val = _parse_scalar(v.text or "", ctype)
                    row_vals[cidx] = val
                elem.clear()
                if max_col < 0:
                    continue
                if header is None:
                    header = [str(row_vals.get(i, "") or "") for i in range(max_col + 1)]
                else:
                    yield {header[i]: row_vals.get(i, None) for i in range(len(header))}


def read_xlsx_dataframe(path: Path, sheet_name=0, usecols=None, index_col=None):
    """Read an .xlsx sheet into a pandas DataFrame (openpyxl preferred, stdlib XML fallback)."""
    import pandas as pd

    try:
        return pd.read_excel(path, sheet_name=sheet_name, usecols=usecols, index_col=index_col)
    except ImportError:
        pass

    target_name = None if sheet_name == 0 else sheet_name
    if usecols is not None:
        keep = set(usecols)
        data = [{k: v for k, v in r.items() if k in keep} for r in iter_xlsx_dicts(path, target_name)]
        df = pd.DataFrame(data)
        ordered = [c for c in usecols if c in df.columns]
        df = df[ordered]
    else:
        df = pd.DataFrame(list(iter_xlsx_dicts(path, target_name)))
    if index_col is not None:
        df = df.set_index(index_col)
    return df
