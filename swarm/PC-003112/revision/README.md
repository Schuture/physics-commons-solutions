# PC-003112 · Git revision

[Download the incremental Git bundle](pc-003112.bundle)

| Item | Value |
|---|---|
| Commit | `82900dfd4889cb9a3c019b9f043abf6304309d59` |
| Direct parent | [`4f01e01981aaa10d10b6ce4ea6e5da1ef39a4465`](https://github.com/Schuture/physics-commons-solutions/commit/4f01e01981aaa10d10b6ce4ea6e5da1ef39a4465) |
| Ref in the bundle | `refs/heads/pc-003112-revision` |
| Bundle SHA-256 | `3201bd17242369e3d080f2a812e32d1c2741afb1940264b2cf10a2393f15f123` |

The [import log](import.txt) shows the two commit IDs, the certificate diff and the 62 checksums. The [fresh extraction test](verification.txt) ran the verifier to completion on all 1,044 vertices with exit status 0. The [regression run](tests.txt) passed seven tests. It also confirmed that the verifier refuses to run with Python assertions disabled.

The bundle carries the revised proof folder as a commit on top of the published submission. The unchanged files, including the other 51 archives, come from its parent. The cover reply, report and bundle distribution files are outside the commit. The [complete extracted folder](../) can also be verified directly without Git.

The [public follow-up](https://github.com/Schuture/physics-commons-solutions/tree/21a565fafb98ec6cd025f5b675d1e0a6c89adb4f/swarm/PC-003112) includes the original session logs and the reconstruction code. Its certificate directory contains 55 archives and its revision directory omits the binary bundle. The complete revision linked above is supplied here as a Git object. If a copy loses the binary download in transit, join the [numbered plain-text parts](parts/) of the very same bundle from this directory and check the hash.

```bash
cat parts/part-*.txt | base64 --decode > pc-003112.bundle
echo '3201bd17242369e3d080f2a812e32d1c2741afb1940264b2cf10a2393f15f123  pc-003112.bundle' | sha256sum -c -
```

To inspect this commit using Git, run the following in a copy of [the source repository](https://github.com/Schuture/physics-commons-solutions) containing the parent, with the downloaded bundle in the repository root. This extracts the revised folder without changing the checked-out branch. Use an unused directory name for `pc-003112-check`.

```bash
git bundle verify pc-003112.bundle
git fetch --no-tags ./pc-003112.bundle refs/heads/pc-003112-revision
git rev-parse FETCH_HEAD
git diff --name-status FETCH_HEAD^ FETCH_HEAD -- swarm/PC-003112/certs
mkdir pc-003112-check
git archive FETCH_HEAD:swarm/PC-003112 | tar -x -C pc-003112-check
cd pc-003112-check
sha256sum -c certs/SHA256SUMS
python3 -u verify_all.py
```

The commit ID printed by `git rev-parse` should match the one above. The certificate diff should list only the ten newly fitted archives and `SHA256SUMS`. The extracted folder contains 61 archives. The verifier needs only the packages listed in [requirements.txt](../requirements.txt).

## Checking the public inputs

The [public input list](public-inputs.txt) records the Git object IDs of the 11 Python files, schedule and 55 archives present at commit [21a565f](https://github.com/Schuture/physics-commons-solutions/commit/21a565fafb98ec6cd025f5b675d1e0a6c89adb4f). Paths are relative to its `swarm/PC-003112` folder. For a local file the corresponding ID is printed by `git hash-object <file>`. The [fresh rebuild](public-rebuild.txt) took only the 51 original archives as inputs and solved all ten replacement slices again. All 62 hashes matched this release. [The verifier run in that rebuilt directory](public-verification.txt) then passed all 1,044 vertices. See [Section 7](../solution.md#7-reproduction-and-records).

The [original session comparison](trace-verification.txt) confirms that the [extraction script](../trace/original/extract.py) from this commit reproduced the 209 selected, redacted tool events from the two public agent logs.

## Additional check of the original calculation

All ten scheduled biased cases of the [original interval code](../lemma4_iv.py) also passed at 28 decimal places, with 101,564 certified leaves in total. The [interval log](legacy-intervals.txt) identifies the nine cases from the interrupted run and the last case checked separately. The revised end-to-end tests above used the integer calculation of Section 4. To repeat both calculations together, run `python3 -u verify_all.py --also-iv`.
