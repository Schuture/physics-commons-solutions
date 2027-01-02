# Research process excerpts (threshold Gaussian boson sampling result)

These files are chronological excerpts of the work logs of the ten autonomous agent runs whose work went into this result, in the order they ran. Each entry carries its UTC timestamp and the elapsed time since the start of that run (the `date` outputs inside the logs show local time where it was EST = UTC−5).

| Folder | Date (UTC) | Wall clock | What it did |
|---|---|---|---|
| `1-original-run/` | 2026-12-28 04:41:04 to 2026-12-28 12:40:44 | 8.0 h | Original research run (the result posted on 2026-12-28) |
| `2-repair/` | 2027-01-01 01:05:57 to 2027-01-01 02:41:10 | 1.6 h | Repair: corrected input model, repaired proofs, computer-assisted checks and Lean lemmas (`2026-12-31-repair/repair/`) |
| `3-hardening-w1/` | 2027-01-01 04:45:22 to 2027-01-01 06:46:17 | 2.0 h | Hardening study W1: transfer lemmas T5 to T9, T7a, K10, K12 (`2027-01-01-hardening/w1/`) |
| `3-hardening-w2/` | 2027-01-01 04:45:23 to 2027-01-01 06:46:55 | 2.0 h | Hardening study W2: bit complexity and per-module cost table (`w2/`) |
| `3-hardening-w3/` | 2027-01-01 04:45:23 to 2027-01-01 06:47:29 | 2.0 h | Hardening study W3: independent Arb/MPFR certificate of the global spin inequality W8 (`w3/`) |
| `3-hardening-w4/` | 2027-01-01 04:45:23 to 2027-01-01 06:50:56 | 2.1 h | Hardening study W4: closed branch (`w4/`) |
| `3-hardening-w5/` | 2027-01-01 04:45:23 to 2027-01-01 06:46:16 | 2.0 h | Hardening study W5: informative branch, front half, F12 correction (`w5/`) |
| `3-hardening-w6/` | 2027-01-01 04:45:23 to 2027-01-01 06:46:28 | 2.0 h | Hardening study W6: fixed-total-photon-number corollary and spectral gap (`w6/`) |
| `3-hardening-w7/` | 2027-01-01 04:45:23 to 2027-01-01 08:16:48 | 3.5 h | Hardening study W7: small-scale implementation of both branches with exact click distributions (`w7/`) |
| `4-hardening-integration/` | 2027-01-01 09:17:53 to 2027-01-01 10:18:50 | 1.0 h | Merged the seven studies into the proof text; verification scripts and numerical demonstration (`2027-01-01-hardening/integration/`) |

The seven hardening studies ran in parallel, each starting from the repaired proof. The first run ended at its 8-hour limit; the others stopped themselves when their work was done.
Runs that only reviewed the work, or only wrote and edited the manuscript text, are not included.

All runs: OpenAI Codex CLI 0.177.3, model gpt-6.3-astra, reasoning effort "max", one continuous session per run.

**What is included.** Only items produced by the agent or its tools: the agent's progress messages (including its final summary), the commands it ran with short output excerpts (at most 15 lines each), literature searches and pages it opened, file edits, and images it viewed. When the agent wrote a file through a shell here-document, the entry shows `[wrote file X, N lines]`; for the Markdown write-ups the first lines of each write are shown. `excerpt.jsonl` holds the same entries in machine-readable form.

**What was removed.**
- The task instructions given to the agent, the input files it was given (the problem statement, the earlier manuscript and proof files, and the outputs of the preceding runs), and all environment/runner messages.
- The model's internal reasoning, which is stored only in encrypted form and has no summary.
- Read-only inspection commands (ls, cat, sed, grep of files), repeated polls of background-job logs (at most one every 5 minutes is kept), and calls to the output-format checker.
- Local paths, host names, user names and job identifiers (replaced by relative paths or placeholders such as `<path>`, `<host>`).
- A small number of sentences and output lines about the project's internal planning and input notes.
Long scripts are collapsed to their first lines; every kept entry is otherwise verbatim.
