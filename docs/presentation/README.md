# Presenting the WI4201 slides

The editable source is `slides.md`. The deck contains 16 main slides and
three backup slides, with speaker notes in HTML comments. Allow roughly
12-15 minutes for the main slides and adjust to the class time available.

## Export in VS Code

1. Install **Marp for VS Code** (`marp-team.marp-vscode`).
2. Open `slides.md` and preview it with `Ctrl+K V`.
3. Run **Marp: Export Slide Deck** from `Ctrl+Shift+P`.
4. Export to `slides.html`, then export `slides.pdf` as a backup.

Alternatively run `export.ps1` in PowerShell. It invokes Marp CLI through
npm, requiring Node.js and access to the npm registry on its first run.
Chrome or Edge is required for PDF export. No Python environment activation
is needed for export. The source and figures are sufficient to rebuild.

HTML and PDF have not yet been exported in this environment because the npm
registry could not be reached and no Marp renderer was installed. Run the
export script locally, or use the VS Code export command, before presenting.

## Present in class

1. Open `slides.html` in Edge or Chrome.
2. Connect the projector and press `Win+P`, then choose **Extend**.
3. Press `P` to open presenter view. Allow the popup if the browser blocks it.
4. Keep presenter view on your laptop. Move the audience slideshow to the projector.
5. Press `F` in the audience window for fullscreen. Use arrow keys to advance.

Keep the `figures` directory alongside the HTML when moving the presentation.
The current exports use local SVG figures. Test the deck offline on the machine
you will use. PDF provides a portable backup with the figures embedded.
Presenter notes are present in HTML source, so do not treat them as confidential.

If presenter view does not work from a local file, serve the repository locally:

```powershell
.\.venv\Scripts\python.exe -m http.server 8000 --bind 127.0.0.1
```

Then open `http://127.0.0.1:8000/docs/presentation/slides.html` in the browser.
Stop the server with Ctrl+C after presenting.

## Refreshing results

Figures and slide tables are snapshots. The timing tables use the saved main
`results/*.csv` files rather than the separate review runs. Solver-history
figures are regenerated deterministically using the current solver, without
replacing the saved timings.

From the repository root:

```powershell
.\.venv\Scripts\python.exe -m docs.presentation.prepare_figures
.\docs\presentation\export.ps1
```

If new experiment results change, update the numeric tables and speaker notes
in `slides.md` as well. Regenerating figures alone does not update slide text.

Sources: assignment instructions in `docs/WI4201_ComputerProject.pdf`, code in
`src/`, saved result CSVs, and the written report supplied in chat. Per-slide
notes identify the specific source and explain qualifications.
