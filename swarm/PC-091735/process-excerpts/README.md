# Research process excerpt (volume-law entanglement in the quantum two-spin glass)

`run/excerpt.md` is a chronological excerpt of the work log of the autonomous agent run that produced this result. Each entry carries its UTC timestamp and the elapsed time since the start of that run (the `date` outputs inside the logs show local time where it was EST = UTC−5).

- Date: 2027-01-01, 02:29:17 to 04:29:59 UTC (2.0 h wall clock, one continuous session; the agent stopped itself after reaching its endpoint)
- Agent: OpenAI Codex CLI 0.177.3, model gpt-6.3-astra, reasoning effort "max"

**Preliminary run.** `preliminary-run/excerpt.md` is an excerpt, made the same way, of the short run (2026-12-31 23:27:39 to 23:52:26 UTC, 0.4 h) that checked the literature and the statement before the main run; its notes were among the main run's inputs.

**What is included.** Only items produced by the agent or its tools: the agent's progress messages (including its final summary), the commands it ran with short output excerpts (at most 15 lines each), literature searches and pages it opened, file edits, and images it viewed. When the agent wrote a file through a shell here-document, the entry shows `[wrote file X, N lines]`; for the Markdown write-ups the first lines of each write are shown. `run/excerpt.jsonl` holds the same entries in machine-readable form.

**What was removed.**
- The task instructions given to the agent, the input files it was given (the problem statement and the notes of the preliminary run below), and all environment/runner messages.
- The model's internal reasoning, which is stored only in encrypted form and has no summary.
- Read-only inspection commands (ls, cat, sed, grep of files), repeated polls of background-job logs (at most one every 5 minutes is kept), and calls to the output-format checker.
- Searches, commands and output lines concerning unrefereed online postings that the submission does not cite.
- Local paths, host names, user names and job identifiers (replaced by relative paths or placeholders such as `<path>`, `<host>`).
- A small number of sentences and output lines about the project's internal planning and input notes.
Long scripts are collapsed to their first lines; every kept entry is otherwise verbatim.
