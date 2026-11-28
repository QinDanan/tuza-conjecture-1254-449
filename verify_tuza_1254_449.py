"""
Independent Verification Suite for:
  "A 1254/449 Universal Upper Bound for Tuza's Conjecture via Blue-Edge Conflict
   Dichotomy and Surviving-Triangle Opposite-Edge Elimination"

Independently verifies:
  1. Exact SymPy rational dual LP certificate:
       898 * tau(G) <= 2508 * nu(G) - 18*r2 - 152*s1 - 152*s2,
     giving tau(G) <= (1254 / 449) * nu(G) (~2.79287305).
  2. Exhaustive verification of Lemma 2.4 (Opposite-Edge Elimination on Conflicting M_1),
     allowing non-packing red-edge coincidences, cross-checked by a standalone exact
     recursive branch-and-bound solver and OR-Tools CP-SAT (with OPTIMAL status checks).
  3. Exhaustive verification of Lemma 2.5 (Blue-Edge Conflict Degree Dichotomy),
     covering all K_3 3-/4-/5-triangle configurations and all K_{1,3} claw configurations,
     allowing non-packing red-edge coincidences and cross-checked by both exact solvers.
  4. Exact verification of the 3/8 opposite-edge bipartition probability (all 16 bit assignments).
  5. Direct construction & validity audit of C_1, C_{2B}, Theorem 1.1, Lemma 2.5, and
     Lemma 2.6(1) on explicit active gadgets and 250 random red-blue graphs.
  6. Direct construction & validity audit of Lemma 4.1 (T_{5,nuc}: tau(G) <= 3n - s0 - 2(s1 + s2))
     on an explicit 3-page book graph (s_1 = 1) and 120 random general graphs.
"""
import random
import sympy as sp
from ortools.sat.python import cp_model


def E(a, b):
    return (a, b) if a < b else (b, a)


def solve_cp_optimal(model):
    solver = cp_model.CpSolver()
    status = solver.Solve(model)
    assert status == cp_model.OPTIMAL, f"CP-SAT did not reach OPTIMAL (status={status})"
    return solver


def exact_max_packing_rb_recursive(n_v, Rset, Bset):
    """Zero-dependency exact branch-and-bound maximum packing solver for F(H)."""
    if Rset & Bset:
        return -1
    tris = []
    for (u, v) in sorted(Rset):
        for w in range(n_v):
            if w in (u, v):
                continue
            e1, e2 = E(u, w), E(v, w)
            if e1 in Bset and e2 in Bset:
                tris.append(((u, v), e1, e2))
    if not tris:
        return 0

    edge_to_bit = {}
    masks = []
    for t in tris:
        mask = 0
        for e in t:
            if e not in edge_to_bit:
                edge_to_bit[e] = 1 << len(edge_to_bit)
            mask |= edge_to_bit[e]
        masks.append(mask)

    m = len(masks)
    best = [0]

    def dfs(idx, used_mask, count):
        if count > best[0]:
            best[0] = count
        if idx == m or count + (m - idx) <= best[0]:
            return
        if (used_mask & masks[idx]) == 0:
            dfs(idx + 1, used_mask | masks[idx], count + 1)
        dfs(idx + 1, used_mask, count)

    dfs(0, 0, 0)
    return best[0]


def max_rb_packing_size(n_v, Rset, Bset, cross_check=True):
    if Rset & Bset:
        return -1
    tris = []
    for (u, v) in Rset:
        for w in range(n_v):
            if w in (u, v):
                continue
            e1, e2 = E(u, w), E(v, w)
            if e1 in Bset and e2 in Bset:
                tris.append(((u, v), e1, e2))
    if not tris:
        return 0
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(tris))]
    e2t = {}
    for i, t in enumerate(tris):
        for e in t:
            e2t.setdefault(e, []).append(i)
    for idxs in e2t.values():
        if len(idxs) > 1:
            m.Add(sum(x[i] for i in idxs) <= 1)
    m.Maximize(sum(x))
    s = solve_cp_optimal(m)
    val = int(round(s.ObjectiveValue()))
    if cross_check:
        rec_val = exact_max_packing_rb_recursive(n_v, Rset, Bset)
        assert val == rec_val, f"Solver mismatch: CP-SAT={val} vs exact recursive={rec_val}"
    return val


def verify_sympy_dual_certificate():
    print("=" * 76)
    print("1. EXACT SYMPY RATIONAL DUAL CERTIFICATE FOR 1254/449 (~2.79287305)")
    print("=" * 76)
    n, a, r0, r1i, r1a, r2 = sp.symbols("n a r0 r1i r1a r2", nonnegative=True)
    api, apa, bhi, bha, aka, bht, qs, hso = sp.symbols(
        "api apa bhi bha aka bht qs hso", nonnegative=True
    )
    s0, s1, s2 = sp.symbols("s0 s1 s2", nonnegative=True)

    b_ex = r0 + r1i + r1a + r2
    c_ex = s0 + s1 + s2

    T1 = 3 * n - a
    T2_Qstar = (
        sp.Rational(3, 2) * n
        + sp.Rational(5, 2) * a
        + sp.Rational(3, 2) * b_ex
        - qs
        + sp.Rational(3, 8) * hso
    )
    T2_F2_C1 = (
        sp.Rational(3, 2) * n
        + sp.Rational(5, 2) * a
        + r0
        + r1i
        + r1a
        + sp.Rational(3, 2) * r2
        + sp.Rational(1, 2) * bht
    )
    T2_F2_C2B = (
        sp.Rational(3, 2) * n
        + sp.Rational(5, 2) * a
        + sp.Rational(3, 2) * r0
        + r1i
        + sp.Rational(5, 4) * r1a
        - sp.Rational(1, 4) * aka
        + sp.Rational(1, 2) * r2
    )
    T5_NUC = 3 * n - s0 - 2 * s1 - 2 * s2
    T6_C1 = 3 * n - b_ex + 2 * s0 + 3 * s1 + 3 * s2

    comb = sp.expand(
        310 * T1
        + 16 * T2_Qstar
        + 60 * T2_F2_C1
        + 48 * T2_F2_C2B
        + 308 * T5_NUC
        + 156 * T6_C1
        + 9 * (r1i - api)
        + 3 * (r1i + api - 2 * bhi)
        + 12 * (r1i + r1a + qs - 2 * bht)
        + 6 * (2 * apa - bha)
        + 12 * (aka - apa)
        + 6 * (bhi + bha - bht)
        + 4 * (qs - c_ex)
        + 6 * (api - hso)
    )
    tau_sum = 310 + 16 + 60 + 48 + 308 + 156
    assert tau_sum == 898
    expected = 2508 * n - 18 * r2 - 152 * s1 - 152 * s2
    assert comb == expected, f"Mismatch! Got: {comb}"
    bound = sp.Rational(2508, 898)
    assert bound == sp.Rational(1254, 449)
    assert bound < sp.Rational(81, 29)
    assert bound < sp.Rational(165, 59)
    print(f"[PASS] Exact identity: 898 * tau(G) <= {comb} <= 2508 * nu(G)")
    print("       Dividing by 2:  449 * tau(G) <= 1254 * nu(G)")
    print(f"       tau(G) <= 1254/449 * nu(G) = {float(bound):.10f}")
    print(f"       Margin below 81/29  = {float(sp.Rational(81, 29) - bound):.10f}")
    print(f"       Margin below 165/59 = {float(sp.Rational(165, 59) - bound):.10f}")


def verify_lemma_2_4_exhaustive():
    print("\n" + "=" * 76)
    print("2. EXHAUSTIVE CHECK OF LEMMA 2.4 (OPPOSITE-EDGE ELIMINATION ON M_1)")
    print("=" * 76)
    total_configs = 0
    for r_b, b_b_surv in [(E(0, 3), E(1, 3)), (E(1, 3), E(0, 3))]:
        r_a = E(0, 2)
        b_a_surv = E(1, 2)
        B_surv = {E(0, 1), b_a_surv, b_b_surv}
        R_M = {r_a, r_b}
        for w_a in range(6):
            if w_a in (0, 1, 2):
                continue
            bm_a = {E(0, w_a), E(2, w_a)}
            if bm_a & (B_surv | R_M):
                continue
            opp_a = E(1, w_a)
            if opp_a in B_surv or opp_a in R_M or opp_a in bm_a:
                continue
            for w_b in range(6):
                if w_b in r_b:
                    continue
                bm_b = {E(r_b[0], w_b), E(r_b[1], w_b)}
                if bm_b & (B_surv | R_M | bm_a) or opp_a in bm_b:
                    continue
                for ea in bm_a:
                    for eb in bm_b:
                        common = set(ea) & set(eb)
                        if len(common) != 1:
                            continue
                        rQ = E(*sorted(set(ea) ^ set(eb)))
                        # Allow rQ == opp_a (non-packing red-edge coincidence); forbid only B_all and R_M
                        if rQ in B_surv or rQ in R_M or rQ in bm_a or rQ in bm_b:
                            continue
                        total_configs += 1
                        nu = max_rb_packing_size(
                            6, R_M | {opp_a, rQ}, B_surv | bm_a | bm_b, cross_check=True
                        )
                        assert nu >= 3, (
                            f"Lemma 2.4 counterexample: nu={nu} for w_a={w_a}, w_b={w_b}"
                        )
    print(
        f"[PASS] Exhaustively checked {total_configs} valid conflicting M_1 configurations"
    )
    print("       (dual-verified by exact recursive solver + CP-SAT OPTIMAL; 0 violations).")


def verify_lemma_2_5_exhaustive():
    print("\n" + "=" * 76)
    print("3. EXHAUSTIVE CHECK OF LEMMA 2.5 (BLUE-EDGE CONFLICT DEGREE DICHOTOMY)")
    print("=" * 76)

    # Part A: K_3 in H_1
    rT, rTa, rTb = E(1, 2), E(2, 3), E(1, 3)
    B_surv = {E(0, 1), E(0, 2), E(0, 3)}
    R_M = {rT, rTa, rTb}
    k3_checked = 0
    k3_survivors = 0
    for w in range(7):
        if w in (1, 2):
            continue
        BT = {E(1, w), E(2, w)}
        if BT & (B_surv | R_M):
            continue
        for wa in range(7):
            if wa in (2, 3):
                continue
            BTa = {E(2, wa), E(3, wa)}
            if BTa & (B_surv | R_M | BT):
                continue
            for wb in range(7):
                if wb in (1, 3):
                    continue
                BTb = {E(1, wb), E(3, wb)}
                if BTb & (B_surv | R_M | BT | BTa):
                    continue
                B_all = B_surv | BT | BTa | BTb
                for bT_a, bT_b in [(E(1, w), E(2, w)), (E(2, w), E(1, w))]:
                    for ba in BTa:
                        if len(set(bT_a) & set(ba)) != 1:
                            continue
                        ra = E(*sorted(set(bT_a) ^ set(ba)))
                        if ra in B_all or ra in R_M:
                            continue
                        for bb in BTb:
                            if len(set(bT_b) & set(bb)) != 1:
                                continue
                            rb = E(*sorted(set(bT_b) ^ set(bb)))
                            if rb in B_all or rb in R_M or rb == ra:
                                continue
                            k3_checked += 1
                            nu = max_rb_packing_size(
                                7, R_M | {ra, rb}, B_all, cross_check=True
                            )
                            if nu <= 3:
                                k3_survivors += 1
                                assert len({w, wa, wb}) == 3
                                assert bT_a == E(2, w) and ba == E(2, wa)
                                assert bT_b == E(1, w) and bb == E(1, wb)

    # 4-triangle extensions of the unique K_3 survivor (w=4, wa=5, wb=6).
    # Allow rp to coincide with existing non-packing red edges R_nonpack = {(4,5), (4,6)};
    # forbid only overlap with R_M4 and B_all4.
    R_M3 = {E(1, 2), E(2, 3), E(1, 3)}
    R_nonpack3 = {E(4, 5), E(4, 6)}
    R3 = R_M3 | R_nonpack3
    B_M3 = {E(1, 4), E(2, 4), E(2, 5), E(3, 5), E(1, 6), E(3, 6)}
    B3 = B_surv | B_M3
    k3_ext4_checked = 0
    k3_ext4_valid = []
    for e_sh in [E(0, 1), E(0, 2)]:
        for z in range(8):
            if z in e_sh:
                continue
            for u_r in e_sh:
                rTp = E(u_r, z)
                b_other = E(e_sh[0] + e_sh[1] - u_r, z)
                if rTp in R3 or rTp in B3 or b_other in R3 or b_other in B_M3:
                    continue
                for wp in range(9):
                    if wp in rTp:
                        continue
                    BTp = {E(rTp[0], wp), E(rTp[1], wp)}
                    if BTp & (R3 | B3 | {rTp, b_other}):
                        continue
                    B_all4 = B3 | {b_other} | BTp
                    R_M4 = R_M3 | {rTp}
                    for bp in BTp:
                        if len({2, 4} & set(bp)) != 1:
                            continue
                        rp = E(*sorted({2, 4} ^ set(bp)))
                        # Relaxed filter: allow rp in R_nonpack3; forbid only R_M4 and B_all4
                        if rp in R_M4 or rp in B_all4:
                            continue
                        k3_ext4_checked += 1
                        nu = max_rb_packing_size(
                            9, R3 | {rTp, rp}, B_all4, cross_check=True
                        )
                        if nu <= 4:
                            k3_ext4_valid.append((e_sh, rTp, b_other, wp, bp, rp))
                            assert E(0, 4) in BTp

    assert len(k3_ext4_valid) == 1
    R_M4 = R_M3 | {E(0, 7)}
    R4 = R3 | {E(0, 7), E(2, 7)}
    B_M4 = B_M3 | {E(0, 4), E(4, 7)}
    B4 = B_surv | B_M4 | {E(1, 7)}
    k3_ext5_checked = 0
    k3_ext5_survivors = 0
    for e_sh in [E(0, 1), E(0, 2)]:
        for z in range(9):
            if z in e_sh:
                continue
            for u_r in e_sh:
                rTpp = E(u_r, z)
                b_other = E(e_sh[0] + e_sh[1] - u_r, z)
                if rTpp in R4 or rTpp in B4 or b_other in R4 or b_other in B_M4:
                    continue
                for wpp in range(10):
                    if wpp in rTpp:
                        continue
                    BTpp = {E(rTpp[0], wpp), E(rTpp[1], wpp)}
                    if BTpp & (R4 | B4 | {rTpp, b_other}):
                        continue
                    B_all5 = B4 | {b_other} | BTpp
                    R_M5 = R_M4 | {rTpp}
                    for bpp in BTpp:
                        if len({1, 4} & set(bpp)) != 1:
                            continue
                        rpp = E(*sorted({1, 4} ^ set(bpp)))
                        # Relaxed filter: allow rpp in non-packing red edges; forbid only R_M5 and B_all5
                        if rpp in R_M5 or rpp in B_all5:
                            continue
                        k3_ext5_checked += 1
                        nu = max_rb_packing_size(
                            10, R4 | {rTpp, rpp}, B_all5, cross_check=True
                        )
                        if nu <= 5:
                            k3_ext5_survivors += 1
    assert k3_ext5_survivors == 0
    print(
        f"[PASS] K_3 case: {k3_checked} 3-tri configs ({k3_survivors} isomorphic copies of unique nu=3 survivor),"
    )
    print(
        f"       {k3_ext4_checked} 4-tri extensions (1 unique nu=4 survivor forcing xw in B_M(T')),"
    )
    print(
        f"       {k3_ext5_checked} 5-tri extensions (0 survivors with nu <= 5; non-packing red coincidences allowed)."
    )

    # Part B: K_{1,3} claw in H_1
    claw_checked = 0
    claw_survivors = 0
    for orient_a in [(0, 3), (1, 3)]:
        for orient_b in [(0, 4), (1, 4)]:
            rT, rTa, rTb = E(0, 2), E(*orient_a), E(*orient_b)
            R_M = {rT, rTa, rTb}
            B_surv_c = {
                E(0, 1),
                E(1, 2),
                E(1 - orient_a[0], 3),
                E(1 - orient_b[0], 4),
            }
            for w in range(8):
                if w in (0, 2):
                    continue
                BT = {E(0, w), E(2, w)}
                if BT & (B_surv_c | R_M):
                    continue
                for wa in range(8):
                    if wa in orient_a:
                        continue
                    BTa = {E(orient_a[0], wa), E(orient_a[1], wa)}
                    if BTa & (B_surv_c | R_M | BT):
                        continue
                    for wb in range(8):
                        if wb in orient_b:
                            continue
                        BTb = {E(orient_b[0], wb), E(orient_b[1], wb)}
                        if BTb & (B_surv_c | R_M | BT | BTa):
                            continue
                        B_all = B_surv_c | BT | BTa | BTb
                        for bT_a, bT_b in [(E(0, w), E(2, w)), (E(2, w), E(0, w))]:
                            for ba in BTa:
                                if len(set(bT_a) & set(ba)) != 1:
                                    continue
                                ra = E(*sorted(set(bT_a) ^ set(ba)))
                                if ra in B_all or ra in R_M:
                                    continue
                                for bb in BTb:
                                    if len(set(bT_b) & set(bb)) != 1:
                                        continue
                                    rb = E(*sorted(set(bT_b) ^ set(bb)))
                                    if rb in B_all or rb in R_M or rb == ra:
                                        continue
                                    claw_checked += 1
                                    nu = max_rb_packing_size(
                                        8, R_M | {ra, rb}, B_all, cross_check=True
                                    )
                                    if nu <= 3:
                                        claw_survivors += 1
                                        assert orient_a[0] != orient_b[0]
                                        if orient_a[0] == 0:
                                            assert (
                                                wb == w
                                                and bT_a == E(0, w)
                                                and bT_b == E(2, w)
                                            )
                                        else:
                                            assert (
                                                wa == w
                                                and bT_a == E(2, w)
                                                and bT_b == E(0, w)
                                            )
    print(
        f"[PASS] K_{{1,3}} claw case: {claw_checked} 3-tri configs checked ({claw_survivors} isomorphic copies of unique nu=3 survivor)."
    )


def verify_three_eighths_probability():
    print("\n" + "=" * 76)
    print("4. EXACT 3/8 OPPOSITE-EDGE BIPARTITION PROBABILITY CHECK")
    print("=" * 76)
    triggers = 0
    for bu in (0, 1):
        for bv in (0, 1):
            for bx in (0, 1):
                for by in (0, 1):
                    uxy_unmet = (bx != bu) and (by != bu)
                    vxy_unmet = (bx != bv) and (by != bv)
                    if uxy_unmet or vxy_unmet:
                        triggers += 1
    assert triggers == 6
    assert sp.Rational(triggers, 16) == sp.Rational(3, 8)
    print(
        f"[PASS] Exactly {triggers}/16 = 3/8 bit assignments on {{u, v, x, y}} trigger xy."
    )


def verify_colored_family_and_c2b():
    print("\n" + "=" * 76)
    print("5. AUDIT OF THEOREM 1.1, LEMMA 2.5, AND COVER C_{2B} ON RED-BLUE GRAPHS")
    print("=" * 76)

    def check_rb_graph(name, n, R, B, fixed_M=None):
        Bset, Rset = set(B), set(R)
        assert not (Bset & Rset)
        tris = []
        for (u, v) in Rset:
            for w in range(n):
                if w in (u, v):
                    continue
                e1, e2 = E(u, w), E(v, w)
                if e1 in Bset and e2 in Bset:
                    tris.append(((u, v), e1, e2, w))
        if not tris:
            return False
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(len(tris))]
        e2t = {}
        for i, (r, b1, b2, w) in enumerate(tris):
            for e in (r, b1, b2):
                e2t.setdefault(e, []).append(i)
        for idxs in e2t.values():
            if len(idxs) > 1:
                m.Add(sum(x[i] for i in idxs) <= 1)
        m.Maximize(sum(x))
        s = solve_cp_optimal(m)
        p_nu = int(round(s.ObjectiveValue()))

        if fixed_M is not None:
            used = set()
            M = []
            for r, w in fixed_M:
                r = E(*r)
                b1, b2 = E(r[0], w), E(r[1], w)
                assert r in Rset and b1 in Bset and b2 in Bset
                for e in (r, b1, b2):
                    assert e not in used
                    used.add(e)
                M.append((r, b1, b2, w))
            assert len(M) == p_nu, f"fixed_M size {len(M)} != nu={p_nu}"
        else:
            M = [tris[i] for i in range(len(tris)) if s.Value(x[i]) == 1]

        B_M = set()
        R_M = set()
        for r, b1, b2, w in M:
            R_M.add(r)
            B_M.add(b1)
            B_M.add(b2)

        r2i = {M[i][0]: i for i in range(len(M))}
        red_deg = {M[i][0]: 0 for i in range(len(M))}
        for r, b1, b2, w in tris:
            if r in red_deg:
                red_deg[r] += 1
        u_priv = sum(1 for cnt in red_deg.values() if cnt == 1)
        M0_priv = {i for i in range(len(M)) if red_deg[M[i][0]] == 1}

        surv = {i: [] for i in range(len(M))}
        for r, b1, b2, w in tris:
            if r in r2i and b1 not in B_M and b2 not in B_M:
                surv[r2i[r]].append((r, b1, b2, w))
        M0 = [i for i in range(len(M)) if len(surv[i]) == 0]
        M1 = [i for i in range(len(M)) if len(surv[i]) == 1]
        M2 = [i for i in range(len(M)) if len(surv[i]) >= 2]

        b2m1 = {}
        for i in M1:
            b2m1[M[i][1]] = i
            b2m1[M[i][2]] = i

        GB_edges = set()
        K_edges = set()
        K_deg = {i: 0 for i in M1}
        for r, b1, b2, w in tris:
            if r not in R_M and b1 in b2m1 and b2 in b2m1 and b2m1[b1] != b2m1[b2]:
                a_, b_ = b2m1[b1], b2m1[b2]
                GB_edges.add((min(b1, b2), max(b1, b2)))
                e_ = (min(a_, b_), max(a_, b_))
                if e_ not in K_edges:
                    K_edges.add(e_)
                    K_deg[a_] += 1
                    K_deg[b_] += 1

        M1_iso = [i for i in M1 if K_deg[i] == 0]
        M1_act = [i for i in M1 if K_deg[i] >= 1]
        if fixed_M is not None:
            assert len(M1_act) >= 3, f"Gadget {name} has |M1_act|={len(M1_act)}"

        ak = 0
        S_B = set()
        if M1_act:
            gb_deg = {M[i][1]: 0 for i in M1_act}
            for i in M1_act:
                gb_deg[M[i][2]] = 0
            for e1, e2 in GB_edges:
                gb_deg[e1] += 1
                gb_deg[e2] += 1
            for i in M1_act:
                d1, d2 = gb_deg[M[i][1]], gb_deg[M[i][2]]
                assert min(d1, d2) <= 1, f"Degree dichotomy violated on {name}"

            mk = cp_model.CpModel()
            xk = {i: mk.NewBoolVar(f"k{i}") for i in M1_act}
            for a_, b_ in K_edges:
                mk.Add(xk[a_] + xk[b_] <= 1)
            mk.Maximize(sum(xk.values()))
            sk = solve_cp_optimal(mk)
            ak = int(round(sk.ObjectiveValue()))

            verts = list(gb_deg.keys())
            mg = cp_model.CpModel()
            xg = {v: mg.NewBoolVar(f"g{v}") for v in verts}
            for e1, e2 in GB_edges:
                mg.Add(xg[e1] + xg[e2] <= 1)
            mg.Maximize(sum(xg.values()))
            sg = solve_cp_optimal(mg)
            alpha_GB = int(round(sg.ObjectiveValue()))
            assert 2 * alpha_GB >= len(M1_act) + ak
            S_B = {v for v in verts if sg.Value(xg[v]) == 0}

        C2B = {M[i][0] for i in range(len(M)) if i not in M0_priv}
        for i in M0:
            C2B.add(M[i][1])
            C2B.add(M[i][2])
        C2B |= S_B
        for i in M1_iso:
            w_T = M[i][3]
            x_T = surv[i][0][3]
            opp = E(w_T, x_T)
            if opp in Rset and opp not in R_M:
                C2B.add(opp)
        for r, b1, b2, w in tris:
            assert (r in C2B) or (b1 in C2B) or (b2 in C2B), f"C_2B missed triangle on {name}!"
        assert 2 * len(C2B) <= (
            2 * (3 * len(M0) - u_priv)
            + 4 * len(M1_iso)
            + 5 * len(M1_act)
            - ak
            + 2 * len(M2)
        )

        H1_edges = [(surv[i][0][1], surv[i][0][2]) for i in M1]
        H1_verts = list({e for pair in H1_edges for e in pair})
        V1 = set()
        if H1_edges:
            mh = cp_model.CpModel()
            xh = {v: mh.NewBoolVar(f"h{idx}") for idx, v in enumerate(H1_verts)}
            for e1, e2 in H1_edges:
                mh.Add(xh[e1] + xh[e2] >= 1)
            mh.Minimize(sum(xh.values()))
            sh = solve_cp_optimal(mh)
            V1 = {v for v in H1_verts if sh.Value(xh[v]) == 1}
        C1 = set(B_M) | {M[i][0] for i in M2} | V1
        for r, b1, b2, w in tris:
            assert (r in C1) or (b1 in C1) or (b2 in C1), f"C_1 missed triangle on {name}!"
        assert 2 * min(len(C1), len(C2B)) <= 5 * p_nu - u_priv

        if name != "rand":
            print(
                f"  [PASS] {name:24s}: nu={p_nu}, |M1_act|={len(M1_act)}, ak={ak}, |C_1|={len(C1)}, |C_2B|={len(C2B)}"
            )
        return len(M1_act) > 0

    R_k3 = {E(1, 2), E(2, 3), E(1, 3), E(4, 5), E(4, 6)}
    B_k3 = {
        E(0, 1), E(0, 2), E(0, 3),
        E(1, 4), E(2, 4), E(2, 5), E(3, 5), E(1, 6), E(3, 6),
    }
    check_rb_graph(
        "K_3 Active Gadget", 7, R_k3, B_k3,
        fixed_M=[((1, 2), 4), ((2, 3), 5), ((1, 3), 6)]
    )

    R_claw = {E(0, 2), E(0, 3), E(1, 4), E(5, 6), E(2, 4)}
    B_claw = {
        E(0, 1), E(1, 2), E(1, 3), E(0, 4),
        E(0, 5), E(2, 5), E(0, 6), E(3, 6), E(1, 5), E(4, 5),
    }
    check_rb_graph(
        "K_{1,3} Claw Gadget", 7, R_claw, B_claw,
        fixed_M=[((0, 2), 5), ((0, 3), 6), ((1, 4), 5)]
    )

    random.seed(12345)
    for _ in range(250):
        n = random.randint(6, 11)
        p_r = random.uniform(0.18, 0.45)
        p_b = random.uniform(0.30, 0.65)
        R, B = [], []
        for i in range(n):
            for j in range(i + 1, n):
                r = random.random()
                if r < p_r:
                    R.append((i, j))
                elif r < p_r + p_b:
                    B.append((i, j))
        check_rb_graph("rand", n, R, B)
    print(
        "  [PASS] 250 random red-blue graphs: 0 violations of Theorem 1.1, Lemma 2.5, or Cover C_{2B}."
    )


def verify_t5_nuc_general_graphs(num_trials=120):
    print("\n" + "=" * 76)
    print(
        f"6. DIRECT CONSTRUCTION & AUDIT OF LEMMA 4.1 (T5_NUC) ON {num_trials} RANDOM + CONSTRUCTED GRAPHS"
    )
    print("=" * 76)

    def tri_edges(t):
        a, b, c = t
        return (E(a, b), E(a, c), E(b, c))

    def audit_graph(n_v, edges, fixed_P=None):
        eset = set(E(u, v) for u, v in edges)
        tris = []
        for i in range(n_v):
            for j in range(i + 1, n_v):
                if (i, j) not in eset:
                    continue
                for k in range(j + 1, n_v):
                    if (i, k) in eset and (j, k) in eset:
                        tris.append((i, j, k))
        if not tris:
            return 0, 0

        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(len(tris))]
        e2t = {}
        for i, t in enumerate(tris):
            for e in tri_edges(t):
                e2t.setdefault(e, []).append(i)
        for idxs in e2t.values():
            if len(idxs) > 1:
                m.Add(sum(x[i] for i in idxs) <= 1)
        m.Maximize(sum(x))
        s = solve_cp_optimal(m)
        n_pack = int(round(s.ObjectiveValue()))
        if fixed_P is not None:
            used_p = set()
            for t in fixed_P:
                for e in tri_edges(t):
                    assert e in eset and e not in used_p
                    used_p.add(e)
            assert len(fixed_P) == n_pack, f"fixed_P size {len(fixed_P)} != nu={n_pack}"
            P = list(fixed_P)
        else:
            P = [tris[i] for i in range(len(tris)) if s.Value(x[i]) == 1]
        O = {e for t in P for e in tri_edges(t)}

        type1 = [t for t in tris if sum(1 for e in tri_edges(t) if e in O) == 1]
        A = []
        if type1:
            ma = cp_model.CpModel()
            xa = [ma.NewBoolVar(f"a{i}") for i in range(len(type1))]
            e2a = {}
            for i, t in enumerate(type1):
                for e in tri_edges(t):
                    e2a.setdefault(e, []).append(i)
            for idxs in e2a.values():
                if len(idxs) > 1:
                    ma.Add(sum(xa[i] for i in idxs) <= 1)
            ma.Maximize(sum(xa))
            sa = solve_cp_optimal(ma)
            A = [type1[i] for i in range(len(type1)) if sa.Value(xa[i]) == 1]
        EA = {e for t in A for e in tri_edges(t)}

        tris_Gp = [t for t in tris if not (set(tri_edges(t)) & EA)]
        O_p = O - EA
        type_Gp = [sum(1 for e in tri_edges(t) if e in O_p) for t in tris_Gp]
        P_p = []
        if tris_Gp:
            mp = cp_model.CpModel()
            xp = [mp.NewBoolVar(f"p{i}") for i in range(len(tris_Gp))]
            e2p = {}
            for i, t in enumerate(tris_Gp):
                for e in tri_edges(t):
                    e2p.setdefault(e, []).append(i)
            for idxs in e2p.values():
                if len(idxs) > 1:
                    mp.Add(sum(xp[i] for i in idxs) <= 1)
            W_lex = len(tris_Gp) + 1
            mp.Maximize(
                sum(
                    (W_lex + 1 if type_Gp[i] == 2 else 1) * xp[i]
                    for i in range(len(tris_Gp))
                )
            )
            sp_sol = solve_cp_optimal(mp)
            P_p = [tris_Gp[i] for i in range(len(tris_Gp)) if sp_sol.Value(xp[i]) == 1]
        B_star = [t for t in P_p if sum(1 for e in tri_edges(t) if e in O_p) == 2]
        B_Pp = {e for t in P_p for e in tri_edges(t) if e in O_p}

        S_tris = [
            t
            for t in tris_Gp
            if sum(1 for e in tri_edges(t) if e in O_p) == 2
            and not (set(tri_edges(t)) & B_Pp)
        ]
        Q = []
        if S_tris:
            mq = cp_model.CpModel()
            xq = [mq.NewBoolVar(f"q{i}") for i in range(len(S_tris))]
            e2q = {}
            for i, t in enumerate(S_tris):
                for e in tri_edges(t):
                    e2q.setdefault(e, []).append(i)
            for idxs in e2q.values():
                if len(idxs) > 1:
                    mq.Add(sum(xq[i] for i in idxs) <= 1)
            mq.Maximize(sum(xq))
            sq = solve_cp_optimal(mq)
            Q = [S_tris[i] for i in range(len(S_tris)) if sq.Value(xq[i]) == 1]

        B_Q = {e for t in Q for e in tri_edges(t) if e in O_p}

        def red_edge(t):
            for e in tri_edges(t):
                if e not in O_p:
                    return e

        r_to_q = {red_edge(t): i for i, t in enumerate(Q)}
        surv_S = {i: 0 for i in range(len(Q))}
        for t in S_tris:
            re = red_edge(t)
            if re in r_to_q and not (set(tri_edges(t)) & B_Q):
                surv_S[r_to_q[re]] += 1
        M0_S = [i for i in range(len(Q)) if surv_S[i] == 0]
        M12_S = [i for i in range(len(Q)) if surv_S[i] >= 1]

        r_to_Bstar = {red_edge(t): t for t in B_star}
        paired_Bstar = {r_to_Bstar[red_edge(q)] for q in Q}
        C_T5 = set(EA)
        for t in P_p:
            if t not in paired_Bstar:
                for e in tri_edges(t):
                    C_T5.add(e)
        for i, q in enumerate(Q):
            re = red_edge(q)
            C_T5.add(re)
            if i in M0_S:
                tq = r_to_Bstar[re]
                x_v = (set(tq) - set(re)).pop()
                y_v = (set(q) - set(re)).pop()
                opp = E(x_v, y_v)
                if opp in eset and opp not in EA:
                    C_T5.add(opp)

        for t in tris:
            assert any(e in C_T5 for e in tri_edges(t)), f"T5_NUC MISSED TRIANGLE {t}!"
        assert len(C_T5) <= 3 * n_pack - len(M0_S) - 2 * len(M12_S)
        return len(M0_S), len(M12_S)

    constructed_edges = [
        (0, 2), (2, 3), (0, 3),
        (1, 2), (2, 4), (1, 4),
        (0, 5), (5, 6), (0, 6),
        (1, 5), (5, 7), (1, 7),
        (0, 8), (8, 9), (0, 9),
        (1, 8), (8, 10), (1, 10),
        (0, 1),
        (3, 4),
        (6, 7),
        (9, 10),
    ]
    fixed_P_book = [(0, 2, 3), (1, 2, 4), (0, 5, 6), (1, 5, 7), (0, 8, 9), (1, 8, 10)]
    c_s0, c_s12 = audit_graph(11, constructed_edges, fixed_P=fixed_P_book)
    assert c_s12 >= 1, f"Constructed graph expected s1+s2>=1, got {c_s12}"
    print(
        f"  [PASS] Constructed 3-page book graph: s0={c_s0}, s1+s2={c_s12} (|C_T5| <= 3n - s0 - 2(s1+s2) verified)."
    )

    random.seed(20261128)
    tested = 0
    for _ in range(num_trials):
        n_v = random.randint(7, 11)
        p = random.uniform(0.45, 0.85)
        edges = [
            (i, j)
            for i in range(n_v)
            for j in range(i + 1, n_v)
            if random.random() < p
        ]
        audit_graph(n_v, edges)
        tested += 1
    print(
        f"  [PASS] {tested} random general graphs: 0 uncovered triangles, 0 size violations of |C_T5| <= 3n - s0 - 2(s1 + s2)."
    )


if __name__ == "__main__":
    verify_sympy_dual_certificate()
    verify_lemma_2_4_exhaustive()
    verify_lemma_2_5_exhaustive()
    verify_three_eighths_probability()
    verify_colored_family_and_c2b()
    verify_t5_nuc_general_graphs(120)
    print("\nALL INDEPENDENT VERIFICATION CHECKS FOR 1254/449 PASSED WITH ZERO ERRORS!")
