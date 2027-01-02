# Research process excerpt (3D Ising Track 3, Block B1)

`run/excerpt.md` is a chronological excerpt of the work log of the autonomous agent run that produced this result. Each entry carries its UTC timestamp and the elapsed time since the start of that run (the `date` outputs inside the logs show local time where it was EST = UTC−5).

- Date: 2026-12-26, 06:20:19 to 18:24:58 UTC (12.1 h wall clock, one continuous session; it ended at its 12-hour limit)
- Agent: OpenAI Codex CLI 0.177.3, model gpt-6.3-astra, reasoning effort "persistent"

**What is included.** Only items produced by the agent or its tools: the agent's progress messages (including its final summary), the commands it ran with short output excerpts (at most 15 lines each), literature searches and pages it opened, file edits, and images it viewed. When the agent wrote a file through a shell here-document, the entry shows `[wrote file X, N lines]`; for the Markdown write-ups the first lines of each write are shown. `run/excerpt.jsonl` holds the same entries in machine-readable form.

**What was removed.**
- The task instructions given to the agent, the input files it was given (the problem collection text and earlier accepted results), and all environment/runner messages.
- The model's internal reasoning, which is stored only in encrypted form and has no summary.
- Read-only inspection commands (ls, cat, sed, grep of files), repeated polls of background-job logs (at most one every 5 minutes is kept), and calls to the output-format checker.
- Searches, commands and output lines concerning unrefereed online postings that the submission does not cite.
- Local paths, host names, user names and job identifiers (replaced by relative paths or placeholders such as `<path>`, `<host>`).
- A small number of sentences and output lines about the project's internal planning and input notes.
Long scripts are collapsed to their first lines; every kept entry is otherwise verbatim.
