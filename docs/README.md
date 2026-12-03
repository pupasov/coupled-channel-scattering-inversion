# SUSY inversion of NN scattering — interactive site (version 2)

Static site, no build step: GitHub Pages serves these files as they are.

## Pages
- `index.html` — pole explorer: drag S-matrix poles (l = 0), phase, potential and scattering wave are computed in the browser (`js/susy.js`), with a live Numerov check.
- `sd.html` — ³S₁–³D₁ dashboard: PRL 2011 solution (1–3 EPP steps) and the new Reid93/PWA93 fits; phases, potentials vs Reid93, poles, deuteron, parameter table. Data: `data/sd.json`.
- `method.html` — formulas, conventions, checks, data references.
- `textbook.html` and `ch1.html` … `ch7.html` — the textbook: scattering basics, S-matrix poles and resonances, the Darboux transformation, phase-equivalent potentials, threshold conditions for l ≥ 1, effective-range function and complex poles, two coupled channels with live EPP transformations.

## Code
- `js/darboux.js` — single-channel engine: Crum–Krein potential for any l, real or complex poles, phase-equivalent (β) functions; Numerov scattering and bound-state solvers; regularity check.
- `js/epp.js` — port of `epp.py`: EPP step for 2×2 potentials and coupled-channel eigenphases.
- `js/polelab.js`, `js/poleplane.js` — the interactive k-plane used in chapters 2, 5, 6.
- `js/plot.js` — small D3 chart with linked hover.
- `js/susy.js`, `js/home.js` — the home-page explorer (l = 0).

## Editing the chapters
The text of each chapter lives in `tools/chapters/chN.html` (first line `TITLE:`, second `LEDE:`, then HTML with LaTeX in \( … \) and \[ … \]).
After editing, run `python3 tools/chapters.py` in the site folder: it regenerates `chN.html` with the common header, navigation and footer.
You can also edit `chN.html` directly, but then do not run the script, or your edits will be overwritten.

## Publish on GitHub Pages
1. Create a repository on github.com (for example `nn-susy`) and upload the contents of this folder to it (the "Add file → Upload files" button is enough).
2. In the repository: Settings → Pages → Source: "Deploy from a branch", branch `main`, folder `/ (root)` → Save.
3. After a minute the site is at `https://<your-login>.github.io/nn-susy/`.

To look at it locally: `python3 -m http.server` in this folder, then open http://localhost:8000.

## Updating the data
`tools/build_data.py` exports the results of the `nninv` code. Run it from the `nninv` folder:
`python3 ../site/tools/build_data.py` (needs numpy and scipy; about a minute).

## Third-party files
`vendor/d3.min.js` (D3 7.9.0, ISC license) and `vendor/katex/` (KaTeX 0.16.47, MIT license).
Phase-shift data: NN-OnLine, https://nn-online.org — cite PWA93 [Stoks et al., PRC 48, 792 (1993)] and Reid93/NijmI/NijmII [Stoks et al., PRC 49, 2950 (1994)].
