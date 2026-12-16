"""Single-line TSV records with CSV-style doubled quotes."""

from .model import Diagnostic, FormatError


def fields(raw: str, line: int, code: str) -> list[str]:
    """Read tab-free fields of any length without changing csv.field_size_limit.

    None of the supported input dialects embed line breaks or tabs in IDs.
    A large orthogroup can exceed the csv module's process-wide field limit.
    """
    cells = raw.rstrip("\r\n").split("\t")
    for index, cell in enumerate(cells):
        if not cell.startswith('"'):
            continue
        body = cell[1:-1]
        if len(cell) < 2 or not cell.endswith('"') or '"' in body.replace('""', ""):
            raise FormatError(Diagnostic(code, "Invalid TSV quoting.", line))
        cells[index] = body.replace('""', '"')
    return cells
