# Building the Edwards–Anderson papers

The [overview](overview/EA_overview.tex) and each source in [papers](papers) and [inputs](inputs) are standalone pdfLaTeX documents. The bibliographies are part of the sources. The [index](../INDEX.md) maps each paper to its source file. The order of the papers and the volume titles are in [volumes.json](volumes.json). Twelve papers appear twice, each from a single source file.

## One paper

From the repository root, run

```sh
mkdir -p build/one
for pass in 1 2 3
do
    pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=build/one latex/papers/EA_torus_law.tex
done
```

The output is `build/one/EA_torus_law.pdf`. Run the same command with a different source to build another paper. Three passes resolve citations, references and bookmarks. The documents use standard TeX Live packages, including the AMS packages, Latin Modern, geometry, mathtools, microtype, hyperref, xcolor, booktabs and fancyhdr.

## Assembling volumes

The [build script](build.py) uses Python 3.10 or later, PyMuPDF and pdfLaTeX. The distributed volumes were compiled with TeX Live 2025 and PyMuPDF 1.26.6. From the repository root, use a Python environment with the following dependency.

```sh
python3 -m pip install PyMuPDF==1.26.6
python3 latex/build.py --overview
python3 latex/build.py --jobs 2 torus_overlaps cascade_response
```

The overview uses the supplied [diagram of a staggered wall](overview/wall.pdf). To regenerate the diagram, run [draw.py](overview/draw.py) from the overview directory with ReportLab installed. Compiling the overview from the supplied PDF requires only the usual TeX tools.

The overview is written to `build/EA_overview/EA_overview.pdf`, individual typeset papers to `build/EA_*/` and assembled volumes to `build/volumes/`. To rebuild all 33 volumes, the separate inputs and the overview, run

```sh
python3 latex/build.py --jobs 4
python3 latex/build.py --inputs --jobs 2
python3 latex/build.py --overview
cp build/EA_overview/EA_overview.pdf volumes/EA_window_experiment.pdf build/volumes/
```

The [experiment guide](../verification/experiment/README.md) explains how to rebuild the experiment report and its figure separately. That report uses the supplied tables and figure from its own directory.

Use `--papers-only` to stop before assembly or `--assemble-only` to use the existing individual PDFs in the build directory. The assembler calculates the starting pages, typesets the [contents pages](contents), restores the internal links and builds the PDF outlines. It checks the first-page destinations of every paper. The individual papers retain their original printed page numbers. When changing a volume, keep its contents template and manifest in the same order. If pagination changes, check the printed page references and links in the overview and Markdown files before replacing the distributed PDFs.

## Earlier inputs

The [supplementary sources](inputs) include the longer papers on the critical window, spatial order, excitations and earlier fluctuation estimates, three supplements to the transition arguments and four earlier approaches to path comparison. They are provided for tracing the proofs. Some discussions of open questions in earlier papers predate later results. For current statements start with the overview.

The [planar notes](PLANAR_NOTES.md) record the hypotheses behind the earlier numbered statements. Some archived arguments, including the full proof of S13, are unavailable here. Statements that rely on them should be read with those dependencies in mind. Theorem 6.1 in the overview has its own argument in Volume XVI and accompanying [finite calculations](../verification/README.md).
