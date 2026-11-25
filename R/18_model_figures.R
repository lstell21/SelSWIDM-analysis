# Model figures exported by script (A34, 25 Nov 2026).
#
# Two candidate model figures, drawn in Python (matplotlib) by Claude Science's
# scripts: python/fig_model_schematic.py (the rewiring schematic: whom agent i
# can meet; choice by risk perception) and python/fig_model_cld.py (the causal
# loop diagram; its check_loops() asserts that every labelled loop's polarity
# matches its letter before anything is drawn). Both draw at 140 mm and write
# <base>.pdf and <base>.png to plots/print/. They run in the project's virtual
# environment python/.venv: Python 3.14 with the versions pinned in
# python/requirements.txt (Leonard's decision of 25 Nov); the system Pythons are
# not used.

PY_VENV <- "python/.venv"

# The venv's Python; stops with the two commands that create the venv if it is missing.
venv_python <- function(venv = PY_VENV) {
  windows <- .Platform$OS.type == "windows"
  exe <- if (windows) file.path(venv, "Scripts", "python.exe") else file.path(venv, "bin", "python")
  if (!file.exists(exe)) {
    stop("The model figures need the Python environment ", venv, ", which is missing. Create it from Python 3.14:\n  ",
         if (windows) "py -3.14 -m venv python/.venv" else "python3.14 -m venv python/.venv", "\n  ",
         if (windows) "python/.venv/Scripts/python" else "python/.venv/bin/python",
         " -m pip install -r python/requirements.txt", call. = FALSE)
  }
  exe
}

# Runs `script` with the venv's Python (non-interactive matplotlib backend),
# writing <out_base>.pdf and <out_base>.png; returns both paths (a file target).
# Stops with the script's output if it fails or writes nothing.
run_py_figure <- function(script, out_base) {
  py <- venv_python()
  dir.create(dirname(out_base), recursive = TRUE, showWarnings = FALSE)
  old <- Sys.getenv("MPLBACKEND", unset = NA)
  Sys.setenv(MPLBACKEND = "Agg")
  on.exit(if (is.na(old)) Sys.unsetenv("MPLBACKEND") else Sys.setenv(MPLBACKEND = old), add = TRUE)
  files <- paste0(out_base, c(".pdf", ".png"))
  unlink(files)
  out <- suppressWarnings(system2(py, c(shQuote(script), shQuote(out_base)), stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) {
    stop(script, " failed (exit status ", status, "):\n", paste(out, collapse = "\n"), call. = FALSE)
  }
  if (!all(file.exists(files))) stop(script, " did not write ", paste(files[!file.exists(files)], collapse = ", "),
                                     call. = FALSE)
  if (length(out)) message(paste(out, collapse = "\n"))
  files
}
