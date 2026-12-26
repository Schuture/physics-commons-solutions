# PC-003112 · Git revision

[Download the incremental Git bundle](pc-003112.bundle)

| Item | Value |
|---|---|
| Commit | `ae135e730c1a2727e3fc28d720fd55a453072794` |
| Direct parent | [`4f01e01981aaa10d10b6ce4ea6e5da1ef39a4465`](https://github.com/Schuture/physics-commons-solutions/commit/4f01e01981aaa10d10b6ce4ea6e5da1ef39a4465) |
| Ref in the bundle | `refs/heads/pc-003112-revision` |
| Bundle SHA-256 | `80d864636950442613bbc20d5a7eaaeed45d83908265170c5c0a4fd26b3ee6c4` |

The bundle carries the revised proof folder as a commit on top of the published submission. The unchanged files, including the other 51 archives, come from its parent. The cover reply and the bundle itself are outside the commit. The [complete extracted folder](../) can also be verified directly without Git.

To inspect this commit using Git, run the following in a copy of [the source repository](https://github.com/Schuture/physics-commons-solutions) containing the parent, with the downloaded bundle in the repository root. This extracts the revised folder without changing the checked-out branch. Use an unused directory name for `pc-003112-check`.

```bash
git bundle verify pc-003112.bundle
git fetch --no-tags ./pc-003112.bundle refs/heads/pc-003112-revision
git rev-parse FETCH_HEAD
git diff --stat FETCH_HEAD^ FETCH_HEAD
mkdir pc-003112-check
git archive FETCH_HEAD:swarm/PC-003112 | tar -x -C pc-003112-check
cd pc-003112-check
sha256sum -c certs/SHA256SUMS
python3 -u verify_all.py
```

The commit ID printed by `git rev-parse` should match the one above. The verifier needs only the packages listed in [requirements.txt](../requirements.txt).
