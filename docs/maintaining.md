# Maintainer notes

Guidance for whoever publishes this repository. Nothing here is needed to read it or to
reproduce the analysis; that is in the README.

## Serving the interactive figure

`figures/Fig4f_waterlogging_responders.html` is a self-contained page: one file, no network
requests, the SVG and the data embedded in it. It opens by double-clicking a local copy.

GitHub itself will not render it. Markdown in a README is sanitised, so a script cannot run
there, and `raw.githubusercontent.com` serves `.html` as `text/plain`, so a link to the raw
file downloads it instead of opening it. The README therefore shows a static preview image
that links to a GitHub Pages copy.

To make that link work:

1. Repository → **Settings** → **Pages**.
2. Under *Build and deployment*, set **Source** to *Deploy from a branch*.
3. Choose branch **Rhizosphere** and folder **/ (root)**, then *Save*.

The first build takes a minute or two. The page is then at

    https://mghotbi.github.io/HydroStress/figures/Fig4f_waterlogging_responders.html

which is the address the README links to. Pages follows the branch, so a later push that
changes the HTML republishes it automatically.

Two points to be aware of. Pages makes the whole branch publicly readable over the web,
including the data files, even while the repository itself is private on github.com — do not
enable it before the repository is meant to be public. And if the branch is ever renamed, the
Pages source has to be pointed at the new branch by hand.

Without Pages, the page can still be opened through the third-party viewer
`https://htmlpreview.github.io/?` followed by the raw file URL. It works without any setup
but depends on a service outside this repository, so it is a fallback rather than the link to
publish.

## Regenerating the preview image

`figures/preview/Fig4f_preview.png` is a 1200 px raster of the figure, quantised to 128
colours to keep the README light. After changing the figure:

    pdftoppm -r 200 -png -singlefile figures/Fig4f_waterlogging_responders.pdf /tmp/prev
    python3 -c "from PIL import Image; im=Image.open('/tmp/prev.png').convert('RGB'); \
      im.resize((1200, round(im.height*1200/im.width)), Image.LANCZOS) \
      .quantize(colors=128).save('figures/preview/Fig4f_preview.png')"
