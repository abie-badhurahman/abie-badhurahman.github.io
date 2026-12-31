# Abie Badhurahman — personal site (Quarto)

Three sections: **Home** (portfolio), **Research** + **Publications**, **Mining with Moojaboo**.

## 1. Install (once)

- Quarto: https://quarto.org/docs/get-started/
- Git, and a free GitHub account
- Editor: VS Code (with the Quarto extension) or RStudio

## 2. Preview locally

```bash
cd abi-site
quarto preview
```
Opens the site in your browser and reloads on every save.

## 3. Online (GitHub Pages)

Repo: https://github.com/abie-badhurahman/abie-badhurahman.github.io
Site: https://abie-badhurahman.github.io

Settings → Pages → Source: **GitHub Actions**. Every push to `main` rebuilds the site
(`.github/workflows/publish.yml`). Check progress in the repo's **Actions** tab.

A custom domain (e.g. abiebadhurahman.com) is optional, ~USD 10–15/year.

## 4. Day-to-day

| Task | What to do |
|---|---|
| New Moojaboo post | Copy `moojaboo/posts/2026-11-28-welcome/`, rename by date, edit |
| New research page | Copy `research/projects/water-mixing/`, rename, edit |
| Catchment sandbox | The app is one file, `modelling/catchment-sandbox/app/index.html`. Its page text is in `modelling/` and `id/modelling/`. The licence there covers only that folder. |
| Catchment land cover change | `modelling/land-cover-change/app/`: `index.html` and `map.html` are English, `id.html` and `map-id.html` are Indonesian. Change both languages together. The tank parameters are listed in `method.qmd` in both languages; update both if you change them. |
| FloodSim of Landcover Changes | The app is one file, `modelling/floodsim/app/index.html` (English only). Pages and videos for both languages are in `modelling/floodsim/` and `id/modelling/floodsim/`. If you change default parameters, check both pages and the videos. |
| Pyrite oxidation rate laws | The app is one file, `modelling/pyrite-oxidation/app/index.html` (English only). Pages are in `modelling/pyrite-oxidation/` and `id/modelling/pyrite-oxidation/`. If you change default parameters, check both pages and the video. |
| Moojaboo's Water Treatment Sim in Beaker Lite 2 | `modelling/beaker-lite/app/`: `index.html` is the page and `chem.js` the chemistry (English only). Pages are in `modelling/beaker-lite/` and `id/modelling/beaker-lite/`. If you change default waters or doses, check both pages and the video. |
| Diffusion and advection in 3D | The app is one file, `modelling/diffusion-advection/app/index.html` (English only). Pages and videos for both languages are in `modelling/diffusion-advection/` and `id/modelling/diffusion-advection/`. If you change the classroom demo values, check both pages and the videos. |
| Let's mine the coal out of here! | The app is `moojaboo/coal-mine-game/app/index.html` plus two Moojaboo photos (English only). Pages are in `moojaboo/coal-mine-game/` and `id/moojaboo/coal-mine-game/`. If you change the stages or the site layout, check both pages and the video. |
| Add publication | Edit `publications.qmd` |
| CV | Login page `cv/` — the PDF is published only encrypted (`cv/cv.enc`, AES-256-GCM, key = PBKDF2-SHA256 of `username:password`, 600k iterations). Ask Claude to re-encrypt when the CV or password changes. |
| Photo | Put `profile.jpg` in `files/`, uncomment `image:` in `index.qmd` |

## 5. Posting a thought

Create `thoughts/posts/YYYY-MM-DD-short-title/index.qmd`:

```
---
title: "Your title"
description: "One-line summary shown in the list"
date: 2026-12-01
categories: [pit lakes, regulation]
---

Your text in Markdown. Images go in the same folder: ![caption](figure.jpg)
```

Commit it on github.com (Add file → Create new file, type the path above) and the site rebuilds.

## 6. Interactivity

- **Observable JS** (`{ojs}` blocks): sliders, calculators, charts — runs in the browser, no setup. See the water-mixing page.
- **Python** (`{python}` blocks, Plotly/Folium/geemap): needs Python + Jupyter locally. Add `execute: freeze: auto` under `project:` in `_quarto.yml` so GitHub doesn't need Python, and commit the `_freeze/` folder.
- **GEE maps**: export to HTML and embed with `<iframe src="map.html" width="100%" height="500"></iframe>`.
- **Comments**: set up https://giscus.app, then uncomment the block in `moojaboo/_metadata.yml`.
