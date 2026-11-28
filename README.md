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
| Add publication | Edit `publications.qmd` |
| CV | On request by email — not published on the site |
| Photo | Put `profile.jpg` in `files/`, uncomment `image:` in `index.qmd` |

## 5. Interactivity

- **Observable JS** (`{ojs}` blocks): sliders, calculators, charts — runs in the browser, no setup. See the water-mixing page.
- **Python** (`{python}` blocks, Plotly/Folium/geemap): needs Python + Jupyter locally. Add `execute: freeze: auto` under `project:` in `_quarto.yml` so GitHub doesn't need Python, and commit the `_freeze/` folder.
- **GEE maps**: export to HTML and embed with `<iframe src="map.html" width="100%" height="500"></iframe>`.
- **Comments**: set up https://giscus.app, then uncomment the block in `moojaboo/_metadata.yml`.
