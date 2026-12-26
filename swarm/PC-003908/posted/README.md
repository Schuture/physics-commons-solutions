# What can be recovered from the posted files?

The [posted commit](https://github.com/Schuture/physics-commons-solutions/tree/f15a219a1e15b50afbf24ba0cb9a681bf030c235/swarm/PC-003908) identifies the [directory tree](https://api.github.com/repos/Schuture/physics-commons-solutions/git/trees/c674725715084845549bbc84b92fbe75161fb15f) with Git ID `c674725715084845549bbc84b92fbe75161fb15f`. The file list, Unix modes and blob IDs in `manifest.csv` reproduce this tree. Run `python3 audit_posted.py` from the parent directory. It constructs the Git tree object offline, checks its ID and verifies the input blobs for the archived `freq_summary.csv` here along with five pairs of full-spectrum and elastic tables and the three unmodified `synth_*_1024.csv` in the parent directory. The list has no header, configuration files or per-mode tables. The include in the posted generator also refers to [a sibling location](https://github.com/Schuture/physics-commons-solutions/tree/f15a219a1e15b50afbf24ba0cb9a681bf030c235/swarm) outside this directory. The findings concern these posted materials only.

For an independent check in a checkout of the linked repository, run

```sh
rev=f15a219a1e15b50afbf24ba0cb9a681bf030c235
git rev-parse "$rev:swarm/PC-003908"
git ls-tree "$rev:swarm/PC-003908"
git ls-tree -r --name-only "$rev" | grep -E '(^|/)glass2d\.hpp$|(^|/)(pipl_(lo|hi)|ka)_[0-9]+_modes\.csv$'
```

## Information lost in aggregation

The historical summary records means and configuration-bootstrap limits. Within a given configuration and window a permutation of the associations of counts with mode identities leaves these summaries unchanged. They do not specify a mode table. In particular, for nonzero residuals \(r_i\) and fitted fractions \(d_i\), the ratio of the reported means \(\sum d_i/\sum r_i\) weights the per-mode ratios by \(r_i\). A checkable illustration uses two modes in the same configuration and window, with \(r=(1/4,3/4)\). Take \(d=(1/8,3/8)\) or \(d=(1/4,1/4)\). Both give means \(\bar r=1/2,\bar d=1/4,\overline{r-d}=1/4\) and the same ratio of means \(1/2\). Their mean ratios are \(1/2\) and \(2/3\), respectively. All configuration resamples of those means are unchanged. These numbers serve only as an arithmetic example.

The new tables are from a replacement simulation. The archived means are used for historical comparisons and to define the original frequency windows. The five archived spectra and corresponding full-diagonalization elastic tables let the audit check the peak-frequency convention. Large-size elastic tables in the main folder come with a pinned-Hessian stability check. The old large-size code assigned a zero to the negative-eigenvalue count without computing it.
