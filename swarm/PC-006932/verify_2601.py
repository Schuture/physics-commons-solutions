"""Verify all equations of arXiv:2601.02478 and probe the BV_infty^□ sector."""
import sympy as sp
from superform_engine import (
    make_input, Form, d_op, d_dag_op, Delta_op, Q_op, b_op, h_op, box_op,
    mu_op, beta2_op, theta2_2601, f2_2601, m2_2601, b2_2601, m3_2601,
    partial_bilin, partial_trilin, comm_b, comm_b_odd, comm_b_trilin,
    box_comm_bilin, box_comm_trilin, mul_c_left, d_dC_contract_bilin,
    dot_expr, m3h_from_m3,
)

def all_basis_specs(max_N=3):
    """Yield (c_pow, r, m_pow) with N = r + m_pow <= max_N."""
    for N in range(max_N + 1):
        for m in range(N + 1):
            r = N - m
            for cp in (0, 1):
                yield (cp, r, m)

def check_linear():
    print("=== 1. Linear operators ===")
    for spc in all_basis_specs(3):
        f = make_input(1, *spc)
        assert d_op(d_op(f)).is_zero(), f"d^2 != 0 on {spc}"
        assert d_dag_op(d_dag_op(f)).is_zero(), f"(d^dag)^2 != 0 on {spc}"
        assert (d_op(d_dag_op(f)) + d_dag_op(d_op(f)) - box_op(f)).is_zero(), f"[d,d^dag]!=box on {spc}"
        assert h_op(h_op(f)).is_zero(), f"h^2 != 0 on {spc}"
        assert Delta_op(Delta_op(f)).is_zero(), f"Delta^2 != 0 on {spc}"
        assert (d_op(Delta_op(f)) + Delta_op(d_op(f))).is_zero(), f"[d,Delta]!=0 on {spc}"
        assert Q_op(Q_op(f)).is_zero(), f"Q^2 != 0 on {spc}"
        assert b_op(b_op(f)).is_zero(), f"b^2 != 0 on {spc}"
        assert (Q_op(b_op(f)) + b_op(Q_op(f)) - box_op(f)).is_zero(), f"[Q,b]!=box on {spc}"
        # Check Q = e^h d e^{-h}
        eh_d_emh = (lambda x: x + h_op(x))(d_op(f - h_op(f)))
        assert (Q_op(f) - eh_d_emh).is_zero(), f"Q != e^h d e^-h on {spc}"
        # Check ideal invariance of Q, b, box
        N = spc[1] + spc[2]
        if N >= 2:
            assert Q_op(f).is_in_ideal(), f"Q leaves I on {spc}"
            assert b_op(f).is_in_ideal(), f"b leaves I on {spc}"
            assert box_op(f).is_in_ideal(), f"box leaves I on {spc}"
    print("PASS: all linear identities up to N=3")

def check_mu_and_beta2():
    print("\n=== 2. Strict BV^box: mu and beta_2 = [b, mu] ===")
    specs = list(all_basis_specs(2))
    mu_eq11_ok = True
    for s1 in specs:
        for s2 in specs:
            f1, f2 = make_input(1, *s1), make_input(2, *s2)
            g1, g2 = f1.ghost_deg(), f2.ghost_deg()
            # Graded commutativity of mu
            m12 = mu_op(f1, f2)
            m21 = Form(mu_op(f2, f1).terms, m12.k_vecs).scale(-1 if (g1*g2)%2 else 1)
            assert (m12 - m21).is_zero(), f"mu not sym on {s1},{s2}"
            # [Q, mu] = 0
            assert partial_bilin(mu_op, 0, f1, f2).is_zero(), f"[Q,mu]!=0 on {s1},{s2}"
            # beta_2 = [b, mu] check [b, beta_2] = 0 and [Q, beta_2] = [box, mu]
            assert comm_b_odd(beta2_op, f1, f2).is_zero(), f"[b,beta2]!=0 on {s1},{s2}"
            lhs = partial_bilin(beta2_op, -1, f1, f2)
            rhs = box_comm_bilin(mu_op, f1, f2)
            assert (lhs - rhs).is_zero(), f"[Q,beta2]!=[box,mu] on {s1},{s2}:\n{lhs.pretty()}\nvs\n{rhs.pretty()}"
            # Graded symmetry of beta_2 = [b, mu]: beta_2(1,2) = (-1)^{g1*g2} beta_2(2,1)
            b12 = beta2_op(f1, f2)
            b21 = Form(beta2_op(f2, f1).terms, b12.k_vecs).scale(-1 if (g1*g2)%2 else 1)
            assert (b12 - b21).is_zero(), f"beta2 not sym on {s1},{s2}: {b12.pretty()} vs {b21.pretty()}"
    # Check associativity & strict Poisson on a sample of N<=2 triples
    sub = list(all_basis_specs(2))[:10]
    for s1 in sub:
        for s2 in sub:
            for s3 in sub:
                f1, f2, f3 = make_input(1, *s1), make_input(2, *s2), make_input(3, *s3)
                g1, g2, g3 = f1.ghost_deg(), f2.ghost_deg(), f3.ghost_deg()
                ass = mu_op(mu_op(f1, f2), f3) - mu_op(f1, mu_op(f2, f3))
                assert ass.is_zero(), f"mu not assoc on {s1},{s2},{s3}"
                # Strict Poisson for graded-symmetric beta_2 = [b, mu] (deg -1):
                # 2212.04513 Eq. (B.3) with b2(u1, u2) = (-1)^{g1} b2_s(u1, u2):
                # beta_2(f1, mu(f2,f3)) = mu(beta_2(f1,f2), f3) + (-1)^{g2(g1+1)} mu(f2, beta_2(f1,f3))
                lhs = beta2_op(f1, mu_op(f2, f3))
                rhs = mu_op(beta2_op(f1, f2), f3) + mu_op(f2, beta2_op(f1, f3)).scale(-1 if (g2*(g1+1))%2 else 1)
                assert (lhs - rhs).is_zero(), f"Poisson fail on {s1},{s2},{s3}:\n{lhs.pretty()}\nvs\n{rhs.pretty()}"
    print("PASS: strict BV^box identities for mu and beta_2 (including strict associativity & Poisson)")

def check_2601_m2_and_b2():
    print("\n=== 3. arXiv:2601.02478 f_2, m_2, b_2 ===")
    specs = list(all_basis_specs(3))
    sym_fails = 0
    ideal_m2_fails = []
    ideal_b2_fails = []
    for s1 in specs:
        for s2 in specs:
            f1, f2 = make_input(1, *s1), make_input(2, *s2)
            g1, g2 = f1.ghost_deg(), f2.ghost_deg()
            # Check f_2 graded symmetry: |f_2|=-1, 2601 says graded symmetric
            ff12 = f2_2601(f1, f2)
            ff21 = Form(f2_2601(f2, f1).terms, ff12.k_vecs).scale(-1 if (g1*g2)%2 else 1)
            if not (ff12 - ff21).is_zero():
                sym_fails += 1
                if sym_fails <= 3:
                    print(f"  f2 asym on {s1},{s2}: {ff12.pretty()} vs {ff21.pretty()}")
            m12 = m2_2601(f1, f2)
            m21 = Form(m2_2601(f2, f1).terms, m12.k_vecs).scale(-1 if (g1*g2)%2 else 1)
            assert (m12 - m21).is_zero(), f"m2 not sym on {s1},{s2}"
            assert partial_bilin(m2_2601, 0, f1, f2).is_zero(), f"[Q,m2]!=0 on {s1},{s2}"
            N1, N2 = s1[1]+s1[2], s2[1]+s2[2]
            if max(N1, N2) >= 2:
                if not m12.is_in_ideal():
                    ideal_m2_fails.append((s1, s2, m12.mod_ideal().pretty()))
                b12 = b2_2601(f1, f2)
                if not b12.is_in_ideal():
                    ideal_b2_fails.append((s1, s2, b12.mod_ideal().pretty()))
    print(f"f2 symmetry fails: {sym_fails}")
    print(f"m2 ideal fails (up to N=3): {len(ideal_m2_fails)}")
    for x in ideal_m2_fails[:8]:
        print("  FAIL m2:", x)
    print(f"b2 ideal fails (up to N=3): {len(ideal_b2_fails)}")
    for x in ideal_b2_fails[:5]:
        print("  FAIL b2:", x)
    # Print K x K components of m2 to compare with Eq. (23)!
    print("\n--- m2 on K x K (compare 2601.02478 Eq. (23)) ---")
    K_basis = {'lam': (0,0,0), 'A': (0,1,0), 'phi': (1,0,0), 'Ev': (1,1,0), 'E': (0,0,1), 'N': (1,0,1)}
    for n1, s1 in K_basis.items():
        for n2, s2 in K_basis.items():
            if n1 > n2: continue
            res = m2_2601(make_input(1,*s1), make_input(2,*s2)).mod_ideal()
            if not res.is_zero():
                print(f"  m2({n1}, {n2}) = {res.pretty()}")

def check_2601_m3():
    print("\n=== 4. arXiv:2601.02478 m_3 ===")
    K_basis = {'lam': (0,0,0), 'A': (0,1,0), 'phi': (1,0,0), 'Ev': (1,1,0), 'E': (0,0,1), 'N': (1,0,1)}
    # Check C_infty identity: [Q, m_3] = m_2(m_2 x 1 - 1 x m_2)  (check sign!)
    def assoc_m2(f1, f2, f3):
        return m2_2601(m2_2601(f1, f2), f3) - m2_2601(f1, m2_2601(f2, f3))
    print("--- checking sign of [Q, m_3] vs assoc(m_2) on K x K x K ---")
    nontrivial = 0
    for n1, s1 in K_basis.items():
        for n2, s2 in K_basis.items():
            for n3, s3 in K_basis.items():
                f1, f2, f3 = make_input(1,*s1), make_input(2,*s2), make_input(3,*s3)
                dm3 = partial_trilin(m3_2601, -1, f1, f2, f3)
                ass = assoc_m2(f1, f2, f3)
                if not (dm3 - ass).is_zero():
                    if not (dm3 + ass).is_zero():
                        print(f"  MISMATCH ({n1},{n2},{n3}):\n    dm3={dm3.pretty()}\n    ass={ass.pretty()}")
                    else:
                        print(f"  MINUS SIGN on ({n1},{n2},{n3})")
                if not m3_2601(f1, f2, f3).mod_ideal().is_zero():
                    nontrivial += 1
                    print(f"  m3({n1},{n2},{n3}) mod I = {m3_2601(f1,f2,f3).mod_ideal().pretty()}")
    print(f"Nonzero m3 on K^3: {nontrivial}")
    # Check [Q, m_3] = assoc(m_2) and ideal property on triples with max N >= 2!
    specs2 = list(all_basis_specs(2))
    cinf_fails = 0
    ideal_m3_fails = []
    for s1 in specs2:
        for s2 in specs2:
            for s3 in specs2:
                Nmax = max(s1[1]+s1[2], s2[1]+s2[2], s3[1]+s3[2])
                if Nmax < 2: continue
                f1, f2, f3 = make_input(1,*s1), make_input(2,*s2), make_input(3,*s3)
                dm3 = partial_trilin(m3_2601, -1, f1, f2, f3)
                ass = assoc_m2(f1, f2, f3)
                if not (dm3 - ass).is_zero():
                    cinf_fails += 1
                    if cinf_fails <= 3:
                        print(f"  C_inf FAIL ({s1},{s2},{s3}):\n    dm3-ass={(dm3-ass).pretty()}")
                res = m3_2601(f1, f2, f3)
                if not res.is_in_ideal():
                    ideal_m3_fails.append((s1, s2, s3, res.mod_ideal().pretty()))
    print(f"C_inf fails (N<=2, Nmax>=2): {cinf_fails}")
    print(f"m3 ideal fails (N<=2, Nmax>=2): {len(ideal_m3_fails)}")
    for x in ideal_m3_fails[:10]:
        print("  FAIL m3:", x)

if __name__ == '__main__':
    check_linear()
    check_mu_and_beta2()
    check_2601_m2_and_b2()
    check_2601_m3()
