# solFEM / Finite Element Viewer

Python finite-element pre/post-processor and solver UI: CAD import, meshing (Gmsh), assembly constraints, TouchLock contact, static and eigenmode analysis, and results viewing from `.out` files.

## Requirements

- Python 3.10+ (3.11 recommended)
- [Git](https://git-scm.com/download/win) (to clone and collaborate on GitHub)
- **Gmsh** (for volume meshing) — install separately and ensure it is on your `PATH`, or use a Python env that includes the `gmsh` package if you use that workflow
- Optional: **pythonocc / OCP** for STEP import (see your local setup notes)

### Python packages

```bash
cd FiniteElement
python -m venv .venv
.venv\Scripts\activate          # Windows
# source .venv/bin/activate   # Linux/macOS

pip install -r requirements.txt
```

`requirements.txt` lists core dependencies: `numpy`, `scipy`, `PyQt5`, `PyOpenGL`, `msgpack`.

## Run the viewer (GUI)

From the `Modules` folder:

```bash
cd Modules
python interfacer.py
```

Or from `work_directory`:

```bash
cd work_directory
python program.py
```

Choose **viewer** when prompted.

## Run the solver (CLI)

```bash
cd Modules
python fe_solver.py path\to\model.sol
```

## Project layout

| Path | Purpose |
|------|---------|
| `Modules/` | GUI (`interfacer.py`), solver glue, meshing, I/O |
| `Objects/` | Mesh, constraints, results, elements |
| `work_directory/` | Example `.sol` decks and launcher |
| `Icons/` | Toolbar icons |
| `Tutorials_OLD/` | Legacy tutorial input files |

## Share on GitHub (first time)

Do this once on your PC (Git must be installed).

1. **Create an empty repository** on [GitHub](https://github.com/new) (e.g. `FiniteElement` or `solFEM`). Do **not** add a README if you already have one locally.

2. **Open a terminal** in this project folder:

   ```powershell
   cd "C:\Users\matsl\OneDrive\Dokumenter\Python Scripts\FiniteElement"
   ```

3. **Initialize and push:**

   ```powershell
   git init
   git add .
   git status
   git commit -m "Initial commit: FE viewer and solver"
   git branch -M main
   git remote add origin https://github.com/YOUR_USERNAME/YOUR_REPO.git
   git push -u origin main
   ```

   Replace `YOUR_USERNAME` and `YOUR_REPO` with your GitHub details.

4. **Invite your friend**  
   On GitHub: **Settings → Collaborators** (private repo) or send them the public repo URL. They clone with:

   ```bash
   git clone https://github.com/YOUR_USERNAME/YOUR_REPO.git
   ```

## Notes

- `.gitignore` excludes virtualenvs (`.venv_ocp_test/`), `__pycache__`, and large generated files (`*.out`, `*.res`).
- If the project lives in **OneDrive**, sync can sometimes conflict with Git; consider a normal folder (e.g. `C:\dev\FiniteElement`) for active development.
- For a **private** repo, your friend needs collaborator access. For a **public** repo, anyone with the link can clone.

## License

Add a `LICENSE` file if you want others to know how they may use the code (e.g. MIT). Until then, assume all rights reserved.
