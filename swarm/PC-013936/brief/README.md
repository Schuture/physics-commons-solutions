# Short paper

[paper.pdf](paper.pdf) is a seven-page exposition of the main result. [The full proof index](../NOTES.md) specifies the scope of each statement and links the detailed estimates and the original sources. All four vector figures are included.

To regenerate the figures, use Matplotlib and NumPy and run the following in this directory. The point and error data for the first and last plots are read from the saved interval certificates. Figures 2 and 3 are analytic diagrams.

    python3 figures.py

To regenerate the PDF using the included figures, use the Python package typst 0.15.2 and run

    python3 -c 'import typst; typst.compile("paper.typ", output="paper.pdf")'
