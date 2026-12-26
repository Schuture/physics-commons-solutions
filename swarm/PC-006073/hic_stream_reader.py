#!/usr/bin/env python3
"""
Pure-Python streaming HTTP-Range reader for Juicer .hic (v7/v8) files.
Reads header, footer, KR/VC normalization vectors, and intra- or inter-chromosomal
contact matrices at chosen resolutions without downloading multi-GB files.
"""
import io
import math
import struct
import zlib
import urllib.request
import numpy as np


def _http_range(url: str, start: int, length: int, retries: int = 3) -> bytes:
    last_err = None
    for _ in range(retries):
        try:
            req = urllib.request.Request(
                url,
                headers={
                    "User-Agent": "Mozilla/5.0 (compatible; chromatin-analysis/1.0)",
                    "Range": f"bytes={start}-{start + length - 1}",
                },
            )
            with urllib.request.urlopen(req, timeout=60) as resp:
                data = resp.read()
            if len(data) < length:
                # Could be EOF at end of file; acceptable if close to EOF
                pass
            return data
        except Exception as exc:
            last_err = exc
    raise RuntimeError(f"HTTP Range failed for {url} [{start}:{start+length}]: {last_err}")


def _http_content_length(url: str) -> int:
    req = urllib.request.Request(
        url, method="HEAD", headers={"User-Agent": "Mozilla/5.0"}
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        return int(resp.headers["Content-Length"])


def _read_cstr(buf: io.BytesIO) -> str:
    out = bytearray()
    while True:
        c = buf.read(1)
        if not c or c == b"\x00":
            break
        out.extend(c)
    return out.decode("utf-8", errors="replace")


class RemoteHicFile:
    """Minimal verified reader for Juicer .hic v7/v8 files over HTTP Range."""

    def __init__(self, url: str):
        self.url = url
        self.file_size = _http_content_length(url)
        self._parse_header()
        self._parse_footer()

    def _parse_header(self):
        raw = _http_range(self.url, 0, min(131072, self.file_size))
        f = io.BytesIO(raw)
        magic = _read_cstr(f)
        if magic != "HIC":
            raise ValueError(f"Invalid HIC magic: {magic!r}")
        self.version = struct.unpack("<i", f.read(4))[0]
        if self.version not in (7, 8):
            raise ValueError(f"Unsupported .hic version {self.version} (expected 7 or 8)")
        self.master_idx = struct.unpack("<q", f.read(8))[0]
        self.genome = _read_cstr(f)
        n_attr = struct.unpack("<i", f.read(4))[0]
        self.attrs = {}
        for _ in range(n_attr):
            k = _read_cstr(f)
            v = _read_cstr(f)
            self.attrs[k] = v
        n_chr = struct.unpack("<i", f.read(4))[0]
        self.chrs = []
        self.chr_by_name = {}
        for i in range(n_chr):
            name = _read_cstr(f)
            length = struct.unpack("<i", f.read(4))[0]
            self.chrs.append((i, name, length))
            self.chr_by_name[name] = (i, length)
            if name.startswith("chr"):
                self.chr_by_name[name[3:]] = (i, length)
            else:
                self.chr_by_name["chr" + name] = (i, length)
        n_bp = struct.unpack("<i", f.read(4))[0]
        self.bp_resolutions = [struct.unpack("<i", f.read(4))[0] for _ in range(n_bp)]

    def _parse_footer(self):
        # Footer runs from master_idx to end of file (typically a few MB, but first
        # let's fetch master_idx + 4 bytes to know footer index size, and the norm
        # vector index right after expected values).
        # Let's read up to the norm-vector table cleanly: check remaining size first.
        rem = self.file_size - self.master_idx
        # For v8 .hic files, master_idx -> EOF holds:
        #   footer index (nBytes), expected values, normalized expected values,
        #   norm vector index, followed by the norm vectors themselves!
        # Let's first read the first 512 KB from master_idx (or more if nBytes > 512 KB).
        chunk = _http_range(self.url, self.master_idx, min(524288, rem))
        n_bytes = struct.unpack("<i", chunk[:4])[0]
        # We want footer + expected values + norm vector index. Usually all metadata
        # before the actual norm vector payloads is <= n_bytes + 4 MB; let's inspect
        # dynamically and extend if needed.
        fetch_len = min(rem, max(n_bytes + 4_000_000, 1_048_576))
        if fetch_len > len(chunk):
            chunk = _http_range(self.url, self.master_idx, fetch_len)
        f = io.BytesIO(chunk)
        _ = struct.unpack("<i", f.read(4))[0]  # nBytes
        n_entries = struct.unpack("<i", f.read(4))[0]
        self.master_entries = {}
        for _ in range(n_entries):
            key = _read_cstr(f)
            fpos, sz = struct.unpack("<qi", f.read(12))
            self.master_entries[key] = (fpos, sz)

        def _ensure(need_bytes):
            nonlocal chunk, f, fetch_len
            if f.tell() + need_bytes > len(chunk):
                pos = f.tell()
                new_len = min(rem, max(len(chunk) * 2, pos + need_bytes + 2_000_000))
                chunk = _http_range(self.url, self.master_idx, new_len)
                fetch_len = len(chunk)
                f = io.BytesIO(chunk)
                f.seek(pos)

        # Expected values (raw)
        _ensure(4)
        n_exp = struct.unpack("<i", f.read(4))[0]
        self.expected_raw = {}
        for _ in range(n_exp):
            _ensure(64)
            unit = _read_cstr(f)
            bin_size = struct.unpack("<i", f.read(4))[0]
            n_vals = struct.unpack("<i", f.read(4))[0]
            _ensure(8 * n_vals + 4)
            f.seek(8 * n_vals, io.SEEK_CUR)
            n_sf = struct.unpack("<i", f.read(4))[0]
            _ensure(12 * n_sf)
            f.seek(12 * n_sf, io.SEEK_CUR)
            self.expected_raw[(unit, bin_size)] = True

        # Normalized expected values
        _ensure(4)
        n_nexp = struct.unpack("<i", f.read(4))[0]
        for _ in range(n_nexp):
            _ensure(64)
            ntype = _read_cstr(f)
            unit = _read_cstr(f)
            bin_size = struct.unpack("<i", f.read(4))[0]
            n_vals = struct.unpack("<i", f.read(4))[0]
            _ensure(8 * n_vals + 4)
            f.seek(8 * n_vals, io.SEEK_CUR)
            n_sf = struct.unpack("<i", f.read(4))[0]
            _ensure(12 * n_sf)
            f.seek(12 * n_sf, io.SEEK_CUR)

        # Norm vector index
        _ensure(4)
        n_nv = struct.unpack("<i", f.read(4))[0]
        self.norm_index = {}
        for _ in range(n_nv):
            _ensure(64)
            ntype = _read_cstr(f)
            chr_idx = struct.unpack("<i", f.read(4))[0]
            unit = _read_cstr(f)
            bin_size = struct.unpack("<i", f.read(4))[0]
            fpos, sz = struct.unpack("<qi", f.read(12))
            self.norm_index[(ntype, chr_idx, unit, bin_size)] = (fpos, sz)

    def get_norm_vector(self, chr_name: str, resolution: int, norm: str = "KR") -> np.ndarray:
        chr_idx, chr_len = self.chr_by_name[chr_name]
        key = (norm, chr_idx, "BP", resolution)
        if key not in self.norm_index:
            raise KeyError(f"Norm vector {key} not found. Available norms for chr: "
                           f"{[k[0] for k in self.norm_index if k[1]==chr_idx and k[3]==resolution]}")
        fpos, sz = self.norm_index[key]
        raw = _http_range(self.url, fpos, sz)
        n_vals = struct.unpack("<i", raw[:4])[0]
        arr = np.frombuffer(raw, dtype="<f8", count=n_vals, offset=4).copy()
        return arr

    def get_intra_matrix(self, chr_name: str, resolution: int, norm: str = "KR") -> np.ndarray:
        """Return symmetric dense normalized contact matrix for an intra-chromosomal map."""
        chr_idx, chr_len = self.chr_by_name[chr_name]
        key = f"{chr_idx}_{chr_idx}"
        if key not in self.master_entries:
            raise KeyError(f"Matrix entry {key} not in master index")
        mpos, msz = self.master_entries[key]
        mraw = _http_range(self.url, mpos, msz)
        f = io.BytesIO(mraw)
        c1, c2, n_res = struct.unpack("<iii", f.read(12))
        assert c1 == chr_idx and c2 == chr_idx

        target_blocks = None
        for _ in range(n_res):
            unit = _read_cstr(f)
            res_idx = struct.unpack("<i", f.read(4))[0]
            _sum, _occ, _std, _p95 = struct.unpack("<ffff", f.read(16))
            bin_size, blk_bin_cnt, blk_col_cnt, n_blk = struct.unpack("<iiii", f.read(16))
            blocks = [struct.unpack("<iqi", f.read(16)) for _ in range(n_blk)]
            if unit == "BP" and bin_size == resolution:
                target_blocks = blocks
                break

        if target_blocks is None:
            raise KeyError(f"Resolution {resolution} BP not found for {chr_name}")

        n_bins = (chr_len // resolution) + 1
        mat = np.zeros((n_bins, n_bins), dtype=np.float64)

        if not target_blocks:
            return mat

        # Coalesce nearby blocks to minimize HTTP round-trips
        target_blocks.sort(key=lambda x: x[1])
        groups = []
        cur = [target_blocks[0]]
        for blk in target_blocks[1:]:
            prev_end = cur[-1][1] + cur[-1][2]
            if blk[1] - prev_end <= 65536 and (blk[1] + blk[2] - cur[0][1]) <= 8_000_000:
                cur.append(blk)
            else:
                groups.append(cur)
                cur = [blk]
        groups.append(cur)

        for grp in groups:
            g_start = grp[0][1]
            g_end = grp[-1][1] + grp[-1][2]
            buf_all = _http_range(self.url, g_start, g_end - g_start)
            for _bnum, bpos, bsz in grp:
                rel = bpos - g_start
                uncomp = zlib.decompress(buf_all[rel : rel + bsz])
                bf = io.BytesIO(uncomp)
                n_rec = struct.unpack("<i", bf.read(4))[0]
                bx_off, by_off = struct.unpack("<ii", bf.read(8))
                use_float, btype = struct.unpack("<bb", bf.read(2))
                if btype == 1:
                    row_cnt = struct.unpack("<h", bf.read(2))[0]
                    rec_dt = np.dtype([("x", "<i2"), ("c", "<f4" if use_float else "<i2")])
                    rec_sz = rec_dt.itemsize
                    for _ in range(row_cnt):
                        y_rel, col_cnt = struct.unpack("<hh", bf.read(4))
                        y = by_off + y_rel
                        arr = np.frombuffer(bf.read(col_cnt * rec_sz), dtype=rec_dt)
                        if y < n_bins and col_cnt > 0:
                            xs = bx_off + arr["x"].astype(np.int32)
                            cs = arr["c"].astype(np.float64)
                            m = xs < n_bins
                            xs = xs[m]; cs = cs[m]
                            mat[xs, y] += cs
                            nd = xs != y
                            mat[y, xs[nd]] += cs[nd]
                elif btype == 2:
                    n_pts, w = struct.unpack("<ih", bf.read(6))
                    if use_float:
                        vals = np.frombuffer(bf.read(n_pts * 4), dtype="<f4")
                        valid = np.isfinite(vals) & (vals != 0)
                    else:
                        vals = np.frombuffer(bf.read(n_pts * 2), dtype="<i2")
                        valid = (vals != -32768) & (vals != 0)
                    idxs = np.nonzero(valid)[0]
                    if len(idxs) > 0:
                        rs = by_off + (idxs // w)
                        cs_x = bx_off + (idxs % w)
                        vs = vals[idxs].astype(np.float64)
                        m = (cs_x < n_bins) & (rs < n_bins)
                        cs_x = cs_x[m]; rs = rs[m]; vs = vs[m]
                        mat[cs_x, rs] += vs
                        nd = cs_x != rs
                        mat[rs[nd], cs_x[nd]] += vs[nd]
                else:
                    raise ValueError(f"Unknown block type {btype}")

        if norm and norm.upper() != "NONE":
            nv = self.get_norm_vector(chr_name, resolution, norm)
            nv = nv[:n_bins]
            if len(nv) < n_bins:
                nv = np.pad(nv, (0, n_bins - len(nv)), constant_values=np.nan)
            good = np.isfinite(nv) & (nv > 0)
            inv = np.zeros(n_bins, dtype=np.float64)
            inv[good] = 1.0 / nv[good]
            mat *= inv[:, None]
            mat *= inv[None, :]
        return mat

    def get_inter_matrix(self, chr1_name: str, chr2_name: str, resolution: int, norm: str = "KR") -> np.ndarray:
        """Return dense (n_bins_chr1, n_bins_chr2) contact matrix for an inter-chromosomal map."""
        c1_idx, c1_len = self.chr_by_name[chr1_name]
        c2_idx, c2_len = self.chr_by_name[chr2_name]
        if c1_idx == c2_idx:
            return self.get_intra_matrix(chr1_name, resolution, norm=norm)

        swapped = c1_idx > c2_idx
        if swapped:
            a_name, a_idx, a_len = chr2_name, c2_idx, c2_len
            b_name, b_idx, b_len = chr1_name, c1_idx, c1_len
        else:
            a_name, a_idx, a_len = chr1_name, c1_idx, c1_len
            b_name, b_idx, b_len = chr2_name, c2_idx, c2_len

        key = f"{a_idx}_{b_idx}"
        if key not in self.master_entries:
            raise KeyError(f"Inter-chromosomal matrix entry {key} not in master index")
        mpos, msz = self.master_entries[key]
        mraw = _http_range(self.url, mpos, msz)
        f = io.BytesIO(mraw)
        c1, c2, n_res = struct.unpack("<iii", f.read(12))
        assert c1 == a_idx and c2 == b_idx

        target_blocks = None
        for _ in range(n_res):
            unit = _read_cstr(f)
            _res_idx = struct.unpack("<i", f.read(4))[0]
            _sum, _occ, _std, _p95 = struct.unpack("<ffff", f.read(16))
            bin_size, blk_bin_cnt, blk_col_cnt, n_blk = struct.unpack("<iiii", f.read(16))
            blocks = [struct.unpack("<iqi", f.read(16)) for _ in range(n_blk)]
            if unit == "BP" and bin_size == resolution:
                target_blocks = blocks
                break

        if target_blocks is None:
            raise KeyError(f"Resolution {resolution} BP not found for {chr1_name}-{chr2_name}")

        n1 = (a_len // resolution) + 1
        n2 = (b_len // resolution) + 1
        mat = np.zeros((n1, n2), dtype=np.float64)

        if target_blocks:
            target_blocks.sort(key=lambda x: x[1])
            groups = []
            cur = [target_blocks[0]]
            for blk in target_blocks[1:]:
                prev_end = cur[-1][1] + cur[-1][2]
                if blk[1] - prev_end <= 65536 and (blk[1] + blk[2] - cur[0][1]) <= 8_000_000:
                    cur.append(blk)
                else:
                    groups.append(cur)
                    cur = [blk]
            groups.append(cur)

            for grp in groups:
                g_start = grp[0][1]
                g_end = grp[-1][1] + grp[-1][2]
                buf_all = _http_range(self.url, g_start, g_end - g_start)
                for _bnum, bpos, bsz in grp:
                    rel = bpos - g_start
                    uncomp = zlib.decompress(buf_all[rel : rel + bsz])
                    bf = io.BytesIO(uncomp)
                    _n_rec = struct.unpack("<i", bf.read(4))[0]
                    bx_off, by_off = struct.unpack("<ii", bf.read(8))
                    use_float, btype = struct.unpack("<bb", bf.read(2))
                    if btype == 1:
                        row_cnt = struct.unpack("<h", bf.read(2))[0]
                        rec_dt = np.dtype([("x", "<i2"), ("c", "<f4" if use_float else "<i2")])
                        rec_sz = rec_dt.itemsize
                        for _ in range(row_cnt):
                            y_rel, col_cnt = struct.unpack("<hh", bf.read(4))
                            y = by_off + y_rel
                            arr = np.frombuffer(bf.read(col_cnt * rec_sz), dtype=rec_dt)
                            if y < n2 and col_cnt > 0:
                                xs = bx_off + arr["x"].astype(np.int32)
                                cs = arr["c"].astype(np.float64)
                                m = xs < n1
                                mat[xs[m], y] += cs[m]
                    elif btype == 2:
                        n_pts, w = struct.unpack("<ih", bf.read(6))
                        if use_float:
                            vals = np.frombuffer(bf.read(n_pts * 4), dtype="<f4")
                            valid = np.isfinite(vals) & (vals != 0)
                        else:
                            vals = np.frombuffer(bf.read(n_pts * 2), dtype="<i2")
                            valid = (vals != -32768) & (vals != 0)
                        idxs = np.nonzero(valid)[0]
                        if len(idxs) > 0:
                            rs = by_off + (idxs // w)
                            cs_x = bx_off + (idxs % w)
                            vs = vals[idxs].astype(np.float64)
                            m = (cs_x < n1) & (rs < n2)
                            mat[cs_x[m], rs[m]] += vs[m]
                    else:
                        raise ValueError(f"Unknown block type {btype}")

        if norm and norm.upper() != "NONE":
            nv1 = self.get_norm_vector(a_name, resolution, norm)[:n1]
            nv2 = self.get_norm_vector(b_name, resolution, norm)[:n2]
            if len(nv1) < n1:
                nv1 = np.pad(nv1, (0, n1 - len(nv1)), constant_values=np.nan)
            if len(nv2) < n2:
                nv2 = np.pad(nv2, (0, n2 - len(nv2)), constant_values=np.nan)
            inv1 = np.zeros(n1, dtype=np.float64)
            inv2 = np.zeros(n2, dtype=np.float64)
            g1 = np.isfinite(nv1) & (nv1 > 0)
            g2 = np.isfinite(nv2) & (nv2 > 0)
            inv1[g1] = 1.0 / nv1[g1]
            inv2[g2] = 1.0 / nv2[g2]
            mat *= inv1[:, None]
            mat *= inv2[None, :]

        if swapped:
            mat = mat.T.copy()
        return mat


if __name__ == "__main__":
    import time
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98119/suppl/GSE98119_Vian-2018-activated_B_cells_24_hours_WT_30.hic"
    t0 = time.time()
    hf = RemoteHicFile(url)
    print(f"Loaded metadata in {time.time()-t0:.2f}s | version={hf.version} genome={hf.genome} norm_vecs={len(hf.norm_index)}")
    t1 = time.time()
    m = hf.get_intra_matrix("chr19", 100000, norm="KR")
    print(f"Read chr19 100kb KR in {time.time()-t1:.2f}s | shape={m.shape} nnz={np.count_nonzero(m)} sum={m.sum():.1f}")
    # Verify symmetry and KR row-sum uniformity on active bins
    assert np.allclose(m, m.T), "Matrix not symmetric!"
    rs = m.sum(axis=1)
    nz = rs[rs > 0]
    print(f"Row sum CV (KR uniformity check): median={np.median(nz):.1f}, IQR/med={(np.percentile(nz,75)-np.percentile(nz,25))/np.median(nz):.4f}")
