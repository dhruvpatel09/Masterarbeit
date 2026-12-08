#!/usr/bin/env python3
"""Export selected Gaussian pilot figures from the original review archive."""
import argparse
from collections import Counter
import hashlib
from pathlib import Path
from zipfile import ZipFile

import fitz


INDEX = Path(__file__).resolve().parent / "figures/pilot_review/source_pdfs.sha256"
EXPORTS = {
    "1.3": ("hard_cutoff_reference_long_window", "Hard-cutoff potential estimates, [8,31]"),
    "1.5": ("hard_cutoff_reference_short_windows", "Hard-cutoff window comparison"),
    "1.9": ("matched_source_intervals", None),
    "2.2": ("gaussian_profiles_by_mode", None),
    "2.4": ("gaussian_equal_time_conditioning", None),
    "4.4": ("rank3_svd_comparison", "Rank-three SVD and single-width omission"),
}


def source_prefix(archive, paths):
    """Locate one complete set of indexed PDFs under a common archive prefix."""
    members = Counter(archive.namelist())
    first = paths[0]
    prefixes = [name[:-len(first)] for name in members
                if name == first or name.endswith("/" + first)]
    matches = [prefix for prefix in prefixes if all(members[prefix + path] == 1 for path in paths)]
    if len(matches) != 1:
        raise ValueError("Expected one complete set of indexed source PDFs in the archive")
    return matches[0]


def edit_caption(page, member, title):
    if title is None:
        return
    first = min(page.get_text("blocks"), key=lambda block: block[1])
    heading = fitz.Rect(first[:4])
    page.add_redact_annot(heading, fill=(1, 1, 1))
    if member == "1.5":
        tail, = page.search_for("Keep it visible when testing the Gaussian basis.")
        page.add_redact_annot(tail, fill=(1, 1, 1))
    page.apply_redactions(images=0, graphics=0)
    page.insert_text((heading.x0, heading.y1-3), title, fontsize=19, fontname="hebo",
                     color=(.10, .19, .29))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    entries = [line.split("  ", 1) for line in INDEX.read_text().splitlines()]
    with ZipFile(args.archive) as archive:
        prefix = source_prefix(archive, [path for _, path in entries])
        for digest, path in entries:
            member = Path(path).name[:3]
            stem, title = EXPORTS[member]
            raw = archive.read(prefix + path)
            if hashlib.sha256(raw).hexdigest() != digest:
                raise ValueError(f"Source PDF checksum differs for {path}")
            with fitz.open(stream=raw, filetype="pdf") as document:
                if len(document) != 1:
                    raise ValueError(f"Expected one page in {path}")
                page = document[0]
                edit_caption(page, member, title)
                page.get_pixmap(dpi=180).save(args.output_dir/f"{stem}.png")
                svg = page.get_svg_image(text_as_path=True)
                (args.output_dir / f"{stem}.svg").write_text(
                    "\n".join(line.rstrip() for line in svg.splitlines()) + "\n"
                )


if __name__ == "__main__":
    main()
