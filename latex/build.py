"""Compile the papers with pdfLaTeX and assemble the subject volumes."""
from __future__ import annotations

import argparse
import concurrent.futures
import json
from pathlib import Path
import re
import subprocess
import sys

import pymupdf as pdf

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BUILD = ROOT / "build"
VOLUMES = json.loads((HERE / "volumes.json").read_text(encoding="utf8"))


def compile_paper(source, directory=None, passes=3):
    """Keep all generated files in build/ and use the source folder for inputs."""
    directory = directory or BUILD / source.stem
    directory.mkdir(exist_ok=True, parents=True)
    command = ["pdflatex", "-no-shell-escape", "-halt-on-error", "-interaction=nonstopmode",
               "-file-line-error", "-output-directory=" + str(directory), source.name]
    with (directory / "build.txt").open("wb") as log:
        for _ in range(passes):
            status = subprocess.run(command, cwd=source.parent, stdout=log,
                                    stderr=subprocess.STDOUT, check=False)
            if status.returncode:
                raise RuntimeError(f"{source.name} failed. See {directory / 'build.txt'}")
    last = (directory / (source.stem + ".log")).read_text(errors="replace")
    if re.search("There were undefined references|There were undefined citations|multiply defined", last):
        print(f"Check references in {source.name}", file=sys.stderr)
    return directory / (source.stem + ".pdf")


def typeset(sources, jobs):
    failures = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as workers:
        tasks = [workers.submit(compile_paper, s) for s in sources]
        for task in concurrent.futures.as_completed(tasks):
            try:
                print(task.result().name, flush=True)
            except Exception as err:
                failures.append(str(err))
    if failures:
        raise SystemExit("\n".join(failures))


def cover(name, numbers):
    """Update physical page numbers in the one-page table of contents."""
    text = (HERE / "contents" / (name + ".tex")).read_text(encoding="utf8")
    row = re.compile(r"(\\textcolor\{blue\}\{(\d+)\} & .+ & \\textcolor\{blue\}\{)\d+\}")
    if [int(m[2]) for m in row.finditer(text)] != list(range(1, len(numbers)+1)):
        raise ValueError(f"Check the contents rows of {name}")
    text = row.sub(lambda m: m[1] + str(numbers[int(m[2])-1]) + "}", text)
    folder = BUILD / ("contents-" + name)
    folder.mkdir(exist_ok=True, parents=True)
    source = folder / "Contents.tex"
    source.write_text(text, encoding="utf8")
    return compile_paper(source, directory=folder, passes=1)


def merge(name, item, output):
    starts, files, total = [], [], 1
    for stem, title in item["papers"]:
        path = BUILD / stem / (stem + ".pdf")
        starts.append(total + 1)
        files.append(path)
        with pdf.open(path) as d:
            total += len(d)
    first = cover(name, starts)
    doc = pdf.open()
    with pdf.open(first) as d:
        if len(d) != 1:
            raise ValueError(f"Contents of {name} must fit on one page")
        doc.insert_pdf(d, links=False)
    toc = [[1, "Contents", 1]]
    links = []
    for i, (start, path) in enumerate(zip(starts, files), 1):
        toc.append([1, f"{i}. {item['papers'][i-1][1]}", start])
        with pdf.open(path) as d:
            for level, title, page in d.get_toc():
                if 0 < page <= len(d):
                    toc.append([min(level + 1, toc[-1][0] + 1), title, start + page - 1])
            for pg in d:
                for a in pg.get_links():
                    kind = a["kind"]
                    if kind == pdf.LINK_URI:
                        new = dict(kind=kind, uri=a["uri"])
                    elif kind in (pdf.LINK_GOTO, pdf.LINK_NAMED) and 0 <= a.get("page", -1) < len(d):
                        # Named destinations carry PDF user-space coordinates.
                        y = pdf.Point(a.get("to", (0, 0))).y
                        if kind == pdf.LINK_NAMED and y > 0:
                            y = d[a["page"]].rect.height - y
                        new = dict(kind=pdf.LINK_GOTO, page=start-1+a["page"],
                                   to=pdf.Point(0, max(0, y-20)))
                    else:
                        continue
                    new["from"] = a["from"]
                    links.append((pg.number + start-1, new))
            doc.insert_pdf(d, links=False)
    front = doc[0]
    labels = [s for block in front.get_text("dict")["blocks"] for line in block.get("lines", [])
              for s in line["spans"] if s["color"] == 255 and s["bbox"][0] < 89]
    for i, start in enumerate(starts, 1):
        hits = [s for s in labels if s["text"].strip() == str(i)]
        if len(hits) != 1:
            raise ValueError(f"Check row {i} in {name}")
        rect = pdf.Rect(hits[0]["bbox"])
        front.insert_link(dict(kind=pdf.LINK_GOTO, page=start-1, to=pdf.Point(0, 0),
                               **{"from":pdf.Rect(70, rect.y0, 526, rect.y1)}))
    for page, link in links:
        doc[page].insert_link(link)
    doc.set_toc(toc, collapse=1)
    doc.set_metadata({"title": item["title"], "subject":"Edwards–Anderson spin glass, research drafts"})
    path = output / ("EA_" + name + ".pdf")
    doc.save(path, deflate=True, garbage=4)
    doc.close()
    with pdf.open(path) as d:
        if len(d) != total or [a["page"] + 1 for a in d[0].get_links()] != starts:
            raise ValueError(f"Check page numbers in {path}")
        if any(not 0 <= a["page"] < total for pg in d for a in pg.get_links()
               if a["kind"] == pdf.LINK_GOTO):
            raise ValueError(f"Out-of-range reference in {path}")
    print(f"{name}  {total} pages  {len(links)} paper links", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("volumes", nargs="*", help="volume keys as in volumes.json")
    parser.add_argument("--jobs", type=int, default=1, help="parallel pdfLaTeX processes")
    parser.add_argument("--out", type=Path, default=BUILD / "volumes")
    parser.add_argument("--assemble-only", action="store_true", help="reuse previously compiled papers")
    parser.add_argument("--papers-only", action="store_true", help="skip merged volumes")
    parser.add_argument("--inputs", action="store_true", help="compile the supplementary sources only")
    parser.add_argument("--overview", action="store_true", help="compile the overview only")
    args = parser.parse_args()
    if args.jobs < 1 or set(args.volumes) - VOLUMES.keys():
        parser.error("Use a positive job count and volume keys from volumes.json")
    if args.inputs:
        return typeset(sorted((HERE / "inputs").glob("*.tex")), args.jobs)
    if args.overview:
        return typeset([HERE / "overview" / "EA_overview.tex"], 1)
    names = args.volumes or list(VOLUMES)
    if not args.assemble_only:
        sources = {HERE / "papers" / (s + ".tex") for k in names for s, _ in VOLUMES[k]["papers"]}
        typeset(sorted(sources), args.jobs)
    if not args.papers_only:
        args.out.mkdir(exist_ok=True, parents=True)
        for name in names:
            merge(name, VOLUMES[name], args.out)


if __name__ == "__main__":
    main()
