"""Keep supplementary tables at a fixed font size without scaling their text."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FLEXIBLE_COLUMNS = {
    "tab:revision_application_audit": "XXrrrrrrr",
    "tab:revision_targeting": "Xlrrrrrr",
    "tab:revision_failure_aware": "XXrrrr",
}
HEADER_WIDTHS = {
    r"Conv. (\%)": "4em",
    r"Fold conv. (\%)": "4em",
    r"Data conv. (\%)": "4em",
    r"Mean $n_0/n_1$": "4em",
    r"At $10^{-8}$": "4em",
    r"Rescue (\%)": "4em",
    r"Med. $\hat\epsilon$": "3em",
    "Med. updates": "4em",
    "P95 updates": "4em",
    "Max. residual": "4em",
    r"Max. $\kappa$": "3em",
    r"Mean $\Delta_{\rm PL}$": "4em",
    r"P95 $|\Delta_{\rm PL}|$": "4em",
    r"Mean $\Delta_{\rm OS}$": "4em",
    "Cover. and Conv.": "5em",
    "Cover. given Conv.": "5em",
}


def format_table(path):
    source = path.read_text()
    label = re.search(r"\\label\{([^}]+)\}", source).group(1)
    top, body = source.split(r"\toprule", 1)
    body, tail = body.split(r"\bottomrule", 1)
    _, note = tail.split(r"\par\medskip\footnotesize", 1)
    note, _ = note.rsplit(r"\end{table}", 1)
    caption = next(line for line in top.splitlines()
                   if line.startswith(r"\caption{"))
    alignment = re.search(r"\\begin\{tabular\}\{([lr]+)\}", top)
    if alignment:
        alignment = alignment.group(1)
    else:
        # Fixed-font outputs are already formatted and are left byte-identical.
        assert r"\centering\small" in top
        assert r"\setlength{\tabcolsep}{3pt}" in top
        assert r"\resizebox" not in source
        return False
    lines = body.strip().splitlines()
    header = lines[0].removesuffix(r"\\").strip()
    cells = [cell.strip() for cell in header.split("&")]
    assert len(cells) == len(alignment), path
    for i, cell in enumerate(cells):
        if cell in HEADER_WIDTHS:
            cells[i] = (r"\parbox[b]{" + HEADER_WIDTHS[cell]
                        + r"}{\centering " + cell + r"\strut}")
    lines[0] = " & ".join(cells) + r" \\"
    if label in FLEXIBLE_COLUMNS:
        columns = FLEXIBLE_COLUMNS[label].replace(
            "X", r">{\raggedright\arraybackslash}X")
        begin = r"\begin{tabularx}{\textwidth}{@{}" + columns + "@{}}"
        end = r"\bottomrule\end{tabularx}"
    else:
        begin = (r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}"
                 + alignment + "@{}}")
        end = r"\bottomrule\end{tabular*}"
    output = "\n".join([
        r"\begin{table}[!htbp]", r"\centering\small",
        r"\setlength{\tabcolsep}{3pt}", caption,
        r"\label{" + label + "}", begin, r"\toprule",
        *lines, end, r"\par\medskip\footnotesize",
        note.strip(), r"\end{table}", "",
    ])
    # Only headers and layout change; all data rows and emphasis are preserved.
    data_rows = lambda text: [line for line in text.splitlines()
                              if "&" in line and re.search(r"[-+]?\d+\.\d+", line)]
    assert data_rows(source) == data_rows(output), path
    path.write_text(output)
    return True


if __name__ == "__main__":
    for name in (ROOT / "supplement_tables.txt").read_text().splitlines():
        if (ROOT / name).is_file():
            format_table(ROOT / name)
