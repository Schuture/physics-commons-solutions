"""Check Sec. 2.1 against the two ancillary files and the implementation.

Each tuple gives the W indices for s, t, P^2, s-P^2, t-P^2.  The order of
the channels is the one in the table of Sec. 2.2 (shifts 0, 4, 2).
"""
from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path
import re

from rho2_weight4_symbols import F1m_std, parse_m_symbol, sh

REF = Path(__file__).resolve().parent / "ref_data"
CHANNELS = {
    "612|345": ((6, 1, 9, 21, 22), (3, 4, 9, 18, 25)),
    "456|123": ((4, 5, 7, 19, 26), (1, 2, 7, 16, 23)),
    "234|561": ((2, 3, 8, 17, 24), (5, 6, 8, 20, 27)),
}


def log_sign_in_formula(text):
    """Read the relative sign from the displayed dilog formula itself."""
    plain = text.replace(r"\mathrm{Li}", "Li").replace(r"\log", "log")
    compact = "".join(plain.split())
    dilogs = "-Li_2(1-s/P^2)-Li_2(1-t/P^2)"
    logs = "log(s/P^2)log(t/P^2)"
    matches = re.findall(re.escape(dilogs) + r"([+-])" + re.escape(logs), compact)
    assert len(matches) == 1, "Expected one two-dilog definition of the one-mass box"
    return -1 if matches[0] == "-" else 1


def box(ids, log_sign):
    """Expand x tensor ((1-x) y^log_sign) + (x <-> y) by multilinearity."""
    s, t, m, sm, tm = ids
    out = defaultdict(int)
    for a, b, diff in ((s, t, sm), (t, s, tm)):
        for i, u in ((a, 1), (m, -1)):
            for j, v in ((diff, 1), (b, log_sign), (m, -1 - log_sign)):
                out[i, j] += u * v
    return {w: c for w, c in out.items() if c}


def shuffle22(left, right):
    """List all six interleavings, retaining multiplicities of equal words."""
    out = defaultdict(int)
    for (a, b), u in left.items():
        for (c, d), v in right.items():
            for word in ((a, b, c, d), (a, c, b, d), (a, c, d, b),
                         (c, a, b, d), (c, a, d, b), (c, d, a, b)):
                out[word] += u * v
    return {w: c for w, c in out.items() if c}


def one_loop_boxes():
    """Nf[3] and Nf[4] in oneloopmppmppNf1 are the two W9 boxes."""
    data = (REF / "ggggggoneloop.m").read_text()
    row = next(line for line in data.splitlines() if line.startswith("oneloopmppmppNf1="))
    symbols = row.split("},{")[1].removesuffix("}};")
    terms = re.split(r",(?=[+-]?SB\[)", symbols)
    assert len(terms) == 4
    for expr in terms[1:3]:
        matches = re.findall(r"([+-]?)SB\[W\[(\d+)\],W\[(\d+)\]\]", expr)
        assert len(matches) == expr.count("SB[") == 8
        yield {(int(i), int(j)): -1 if sign == "-" else 1 for sign, i, j in matches}


def shift_reference(ref, shift):
    """Apply a leg shift to the four cyclic orbits of letters in the tensor."""
    labels = {}
    for start, size in ((1, 6), (7, 3), (16, 6), (22, 6)):
        for i in range(size):
            labels[start + i] = start + (i + shift) % size
    return {tuple(labels[i] for i in word): c for word, c in ref.items()}


def main():
    data = (REF / "ggggggmppmppNf2.m").read_text()
    ref = parse_m_symbol(data)
    assert len(ref) == data.count("SB[") == 352
    result = json.loads(Path(__file__).with_name("result.json").read_text())
    solution = Path(__file__).with_name("solution.md").read_text()
    for source, text in (("solution.md", solution), ("F1m_std", F1m_std.__doc__),
                         ("result.json", result["box"]["F"])):
        assert log_sign_in_formula(text) == -1, f"Wrong relative log sign in {source}"
    report = result["verification"]
    assert report["channels"] == list(CHANNELS)
    assert report["cyclic_shifts_in_channel_order"] == [0, 4, 2]
    shifts = dict(zip(report["channels"], report["cyclic_shifts_in_channel_order"]))
    for ids, anc, name in zip(CHANNELS["612|345"], one_loop_boxes(), ("W9_left", "W9_right")):
        factor = box(ids, -1)
        assert factor == anc
        assert result["box"][name] == [[c, i, j] for (i, j), c in sorted(factor.items())]
    print("Single boxes agree with result.json and Nf[3], Nf[4] of oneloopmppmppNf1.")
    for sign, count in ((-1, 352), (+1, 589)):
        products = {}
        for channel, (left, right) in CHANNELS.items():
            a, b = box(left, sign), box(right, sign)
            product = shuffle22(a, b)
            # The spurious all-mass word is sensitive to the relative sign.
            m = left[2]
            assert m == right[2]
            assert a.get((m, m), 0) == b.get((m, m), 0) == (0 if sign == -1 else 4)
            assert product.get((m,) * 4, 0) == (0 if sign == -1 else 96)
            if sign == -1:
                for ids, factor in ((left, a), (right, b)):
                    assert F1m_std(*ids) == {w: -c for w, c in factor.items()}
                assert product == sh(F1m_std(*left), F1m_std(*right))
                assert product == shift_reference(ref, shifts[channel])
                assert product == shift_reference(ref, shifts[channel] + 3)
            assert len(product) == count
            products[channel] = product
        assert (products["612|345"] == ref) == (sign == -1)
        overlaps = [len(a.keys() & b.keys()) for a, b in combinations(products.values(), 2)]
        words = set().union(*products.values())
        assert overlaps == [0, 0, 0] and len(words) == 3 * count
        letters = {i for w in words for i in w}
        assert letters == set(range(1, 10)) | set(range(16, 28))
        if sign == -1:
            assert sorted(letters) == report["letters"]
            assert overlaps == report["pairwise_overlaps"]
        saved = report if sign == -1 else report["control_with_only_log_sign_reversed"]
        assert [len(p) for p in products.values()] == saved["channel_words"]
        assert len(words) == saved["total_words"]
        assert products["612|345"].get((9,) * 4, 0) == saved["W9_tensor_power_4"]
        print(f"log sign {sign:+}: {[len(p) for p in products.values()]} words, "
              f"overlaps {overlaps}, union {len(words)}, {len(letters)} letters, "
              f"W9^tensor4 coefficient {products['612|345'].get((9,) * 4, 0)}, "
              f"W9 tensor matches reference: {products['612|345'] == ref}")


if __name__ == "__main__":
    main()
