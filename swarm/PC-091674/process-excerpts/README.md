# Research process excerpts (slit-pupil photon-cost result)

These files are chronological excerpts of the work logs of two autonomous agent runs that produced this result. Each entry carries its UTC timestamp and the elapsed time since the start of that run (local time was EST = UTC−5).

| Folder | Date (UTC) | Wall clock | What it did |
|---|---|---|---|
| `first-run/` | 2026-12-28 04:40:56 to 06:41:36 | 2.0 h (the agent stopped after reaching its endpoint) | Derived and proved the log photon-cost laws; wrote `LOG_LAW.md` and `NOTES.md` |
| `second-run/` | 2026-12-28 07:21:35 to 15:20:55 | 8.0 h | Started from the first run's files; noise, two-dimensional and experimental extensions |

Both runs: OpenAI Codex CLI 0.177.3, model gpt-6.3-astra, reasoning effort "max", one continuous session per run.

**What is included.** Only items produced by the agent or its tools: the agent's progress messages (including its final summary), the commands it ran with short output excerpts (at most 15 lines each), literature searches and pages it opened, file edits, and images it viewed. When the agent wrote a file through a shell here-document, the entry shows `[wrote file X, N lines]`; for the Markdown write-ups (e.g. `NOTES.md`, `LOG_LAW.md`) the first lines of each write are shown. `excerpt.jsonl` holds the same entries in machine-readable form.

**What was removed.**
- The task instructions given to the agent and all environment/runner messages.
- The model's internal reasoning, which is stored only in encrypted form and has no summary.
- Read-only inspection commands (ls, cat, sed, grep of files), repeated polls of the same log, and calls to the output-format checker.
- Local paths, host names, user names and job identifiers (replaced by relative paths or placeholders such as `<path>`, `<host>`).
- A small number of sentences and output lines about the project's internal planning and input notes.
Long scripts are collapsed to their first lines; every kept entry is otherwise verbatim.
