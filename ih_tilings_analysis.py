import csv
import json
import os
import time
from collections import defaultdict

from src.classify import enumerate_full_symmetry_isohedral_tilings
from src.geometry import triangle_vertices
from src.groups import GROUP_BY_NAME, GROUP_ORDER_INDEX
from src.shapes import HEXIAMONDS, SHAPE_IDS, SHAPE_NAMES
from src.tiling import normalize_S
from src.verify import verify_rep
from src.wallpaper import (
    D6,
    FLIP,
    S_of_triangle,
    hnf,
    is_reflection,
    lattice_contains,
    lattice_reduce,
    mat_det,
    mat_vec,
    rotation_order,
    triangle_of_S,
)


def apply_matrix_to_triangle(M, tri):
    return triangle_of_S(mat_vec(M, S_of_triangle(*tri)))


def apply_transform_to_tiles(M, v, tiles):
    vq, vr = v
    out = []
    for T in tiles:
        t2 = []
        for tri in T:
            a, b, s = apply_matrix_to_triangle(M, tri)
            t2.append((a + vq, b + vr, s))
        out.append(sorted(t2))
    return out


def canonical_tiling_signature(L_F, tiles):
    L_F = tuple(tuple(int(x) for x in row) for row in L_F)
    best = None
    for M in D6:
        L_rot = hnf([mat_vec(M, L_F[0]), mat_vec(M, L_F[1])])
        tiles_M = [[apply_matrix_to_triangle(M, tri) for tri in T] for T in tiles]
        for T_anchor in tiles_M:
            v_q, v_r = min((a, b) for a, b, _ in T_anchor)
            canon_tiles = []
            for T in tiles_M:
                shifted = [(a - v_q, b - v_r, s) for a, b, s in T]
                q0, r0 = min((a, b) for a, b, _ in shifted)
                qr, rr = lattice_reduce(L_rot, (q0, r0))
                dq, dr = qr - q0, rr - r0
                canon_tiles.append(
                    tuple(sorted((a + dq, b + dr, s) for a, b, s in shifted))
                )
            canon_tiles.sort()
            sig = (L_rot, tuple(canon_tiles))
            if best is None or sig < best:
                best = sig
    return best


def shape_chirality_sets(blueprint):
    base_S = [S_of_triangle(*t) for t in blueprint]
    rot_norms = {
        normalize_S([mat_vec(M, s) for s in base_S])
        for M in D6
        if mat_det(M) == 1
    }
    ref_norms = {
        normalize_S([mat_vec(M, s) for s in base_S])
        for M in D6
        if mat_det(M) == -1
    }
    is_chiral = not bool(rot_norms & ref_norms)
    return is_chiral, rot_norms, ref_norms


def chirality_breakdown(blueprint, tiles):
    is_chiral, rot_norms, ref_norms = shape_chirality_sets(blueprint)
    if not is_chiral:
        return "achiral", (len(tiles), 0)
    m_L = 0
    m_R = 0
    for T in tiles:
        nS = normalize_S([S_of_triangle(*t) for t in T])
        if nS in rot_norms:
            m_L += 1
        elif nS in ref_norms:
            m_R += 1
        else:
            raise AssertionError("Tile is not congruent to the prototile")
    return "chiral", (m_L, m_R)


def orient_representative_to_left(blueprint, rec):
    ch, (m_L, m_R) = chirality_breakdown(blueprint, rec["tiles"])
    if ch == "chiral" and m_L == 0 and m_R > 0:
        from src.wallpaper import D6_INDEX, mat_mul

        L_new = hnf([mat_vec(FLIP, rec["lattice"][0]), mat_vec(FLIP, rec["lattice"][1])])
        tiles_new = apply_transform_to_tiles(FLIP, (0, 0), rec["tiles"])
        elems_new = {}
        for mi, t in rec["elements"].items():
            M2 = mat_mul(mat_mul(FLIP, D6[mi]), FLIP)
            mi2 = D6_INDEX[M2]
            t2 = lattice_reduce(L_new, mat_vec(FLIP, t))
            elems_new[mi2] = t2
        rec = dict(rec)
        rec["lattice"] = L_new
        rec["elements"] = elems_new
        rec["tiles"] = tiles_new
    return rec


def _canon_cycle(seq):
    return min(
        tuple(s[r:] + s[:r])
        for s in (list(seq), list(reversed(seq)))
        for r in range(len(s))
    )


LAVES_BY_VERTEX_DEGREES = {
    _canon_cycle([6, 6, 6]): "[6^3]",
    _canon_cycle([4, 8, 8]): "[4.8^2]",
    _canon_cycle([4, 6, 12]): "[4.6.12]",
    _canon_cycle([3, 12, 12]): "[3.12^2]",
    _canon_cycle([4, 4, 4, 4]): "[4^4]",
    _canon_cycle([3, 6, 3, 6]): "[3.6.3.6]",
    _canon_cycle([3, 4, 6, 4]): "[3.4.6.4]",
    _canon_cycle([3, 3, 4, 3, 4]): "[3^2.4.3.4]",
    _canon_cycle([3, 3, 3, 4, 4]): "[3^3.4^2]",
    _canon_cycle([3, 3, 3, 3, 6]): "[3^4.6]",
    _canon_cycle([3, 3, 3, 3, 3, 3]): "[3^6]",
}


def _parse_token(tok):
    if tok.endswith("+"):
        return (tok[:-1], 1)
    if tok.endswith("-"):
        return (tok[:-1], -1)
    return (tok, 0)


def _format_token(letter, sign):
    if sign == 0:
        return letter
    return letter + ("+" if sign == 1 else "-")


def canonicalize_incidence_symbol(tile_str, adj_str):
    tile_toks = [_parse_token(x) for x in tile_str.split()]
    adj_toks = [_parse_token(x) for x in adj_str.split()]
    k = len(tile_toks)
    distinct_letters = []
    for l, _ in tile_toks:
        if l not in distinct_letters:
            distinct_letters.append(l)
    assert len(distinct_letters) == len(adj_toks), (tile_str, adj_str)
    adj_map = {l: adj_toks[i] for i, l in enumerate(distinct_letters)}

    letters_out = "abcdef"
    best = None
    for rev in (False, True):
        seq_base = list(tile_toks) if not rev else [(l, -s) for l, s in reversed(tile_toks)]
        for rot in range(k):
            seq = seq_base[rot:] + seq_base[:rot]
            rename = {}
            flip = {}
            new_tile = []
            order_old = []
            for l, s in seq:
                if l not in rename:
                    rename[l] = letters_out[len(rename)]
                    flip[l] = 0 if s == 0 else s
                    order_old.append(l)
                ns = 0 if s == 0 else s * flip[l]
                new_tile.append((rename[l], ns))
            new_adj = []
            for old_l in order_old:
                tgt_l, tgt_s = adj_map[old_l]
                if tgt_s == 0:
                    new_adj.append((rename[tgt_l], 0))
                else:
                    new_adj.append((rename[tgt_l], tgt_s * flip[old_l] * flip[tgt_l]))
            cand = (tuple(new_tile), tuple(new_adj))
            if best is None or cand < best:
                best = cand
    ts = " ".join(_format_token(l, s) for l, s in best[0])
    as_ = " ".join(_format_token(l, s) for l, s in best[1])
    return f"[{ts} ; {as_}]"


_GS_RAW_TABLE = [
    ("IH1",  "[3^6]", "p1",   "c1", "a+ b+ c+ d+ e+ f+", "d+ e+ f+ a+ b+ c+"),
    ("IH2",  "[3^6]", "pg",   "c1", "a+ b+ c+ d+ e+ f+", "b- a- f+ e- d- c+"),
    ("IH3",  "[3^6]", "pg",   "c1", "a+ b+ c+ d+ e+ f+", "c- e+ a- f- b+ d-"),
    ("IH4",  "[3^6]", "p2",   "c1", "a+ b+ c+ d+ e+ f+", "a+ e+ c+ d+ b+ f+"),
    ("IH5",  "[3^6]", "pgg",  "c1", "a+ b+ c+ d+ e+ f+", "a+ e+ d- c- b+ f+"),
    ("IH6",  "[3^6]", "pgg",  "c1", "a+ b+ c+ d+ e+ f+", "a+ e- c+ f- b- d-"),
    ("IH7",  "[3^6]", "p3",   "c1", "a+ b+ c+ d+ e+ f+", "b+ a+ d+ c+ f+ e+"),
    ("IH8",  "[3^6]", "p2",   "c2", "a+ b+ c+ a+ b+ c+", "a+ b+ c+"),
    ("IH9",  "[3^6]", "pgg",  "c2", "a+ b+ c+ a+ b+ c+", "a+ c- b-"),
    ("IH10", "[3^6]", "p3",   "c3", "a+ b+ a+ b+ a+ b+", "b+ a+"),
    ("IH11", "[3^6]", "p6",   "c6", "a+ a+ a+ a+ a+ a+", "a+"),
    ("IH12", "[3^6]", "cm",   "d1", "a b+ c+ d c- b-",   "d c- b- a"),
    ("IH13", "[3^6]", "pmg",  "d1", "a b+ c+ d c- b-",   "d b+ c+ a"),
    ("IH14", "[3^6]", "cm",   "d1", "a+ b+ c+ c- b- a-", "c- b- a-"),
    ("IH15", "[3^6]", "pmg",  "d1", "a+ b+ c+ c- b- a-", "a+ b- c+"),
    ("IH16", "[3^6]", "p31m", "d1", "a+ b+ c+ c- b- a-", "a- c+ b+"),
    ("IH17", "[3^6]", "cmm",  "d2", "a b+ b- a b+ b-",   "a b+"),
    ("IH18", "[3^6]", "p3m1", "d3", "a b a b a b",       "b a"),
    ("IH19", "[3^6]", "p31m", "d3", "a+ a- a+ a- a+ a-", "a-"),
    ("IH20", "[3^6]", "p6m",  "d6", "a a a a a a",       "a"),
    ("IH21", "[3^4.6]", "p6", "c1", "a+ b+ c+ d+ e+",    "b+ a+ c+ e+ d+"),
    ("IH23", "[3^3.4^2]", "p2",  "c1", "a+ b+ c+ d+ e+", "a+ b+ e+ d+ c+"),
    ("IH24", "[3^3.4^2]", "pmg", "c1", "a+ b+ c+ d+ e+", "a+ b+ e+ d- c+"),
    ("IH25", "[3^3.4^2]", "pgg", "c1", "a+ b+ c+ d+ e+", "b- a- e+ d+ c+"),
    ("IH26", "[3^3.4^2]", "cmm", "d1", "a+ a- b+ c b-",  "a+ b- c"),
    ("IH33", "[3.6.3.6]", "p3",   "c1", "a+ b+ c+ d+", "d+ c+ b+ a+"),
    ("IH34", "[3.6.3.6]", "p6",   "c2", "a+ b+ a+ b+", "b+ a+"),
    ("IH35", "[3.6.3.6]", "p3m1", "d1", "a+ b+ b- a-", "a+ b+"),
    ("IH36", "[3.6.3.6]", "p31m", "d1", "a+ a- b+ b-", "b- a-"),
    ("IH37", "[3.6.3.6]", "p6m",  "d2", "a+ a- a+ a-", "a+"),
    ("IH41", "[4^4]", "p1",  "c1", "a+ b+ c+ d+", "c+ d+ a+ b+"),
    ("IH42", "[4^4]", "pm",  "c1", "a+ b+ c+ d+", "c+ b- a+ d-"),
    ("IH43", "[4^4]", "pg",  "c1", "a+ b+ c+ d+", "c- d+ a- b+"),
    ("IH44", "[4^4]", "pg",  "c1", "a+ b+ c+ d+", "b- a- d- c-"),
    ("IH45", "[4^4]", "cm",  "c1", "a+ b+ c+ d+", "c- b- a- d-"),
    ("IH46", "[4^4]", "p2",  "c1", "a+ b+ c+ d+", "a+ b+ c+ d+"),
    ("IH47", "[4^4]", "p2",  "c1", "a+ b+ c+ d+", "c+ b+ a+ d+"),
    ("IH48", "[4^4]", "pmm", "c1", "a+ b+ c+ d+", "a- b- c- d-"),
    ("IH49", "[4^4]", "pmg", "c1", "a+ b+ c+ d+", "a- b+ c- d+"),
    ("IH50", "[4^4]", "pmg", "c1", "a+ b+ c+ d+", "c+ b- a+ d+"),
    ("IH51", "[4^4]", "pgg", "c1", "a+ b+ c+ d+", "c- b+ a- d+"),
    ("IH52", "[4^4]", "pgg", "c1", "a+ b+ c+ d+", "c- d- a- b-"),
    ("IH53", "[4^4]", "pgg", "c1", "a+ b+ c+ d+", "b- a- c+ d+"),
    ("IH54", "[4^4]", "cmm", "c1", "a+ b+ c+ d+", "a- b- c- d+"),
    ("IH57", "[4^4]", "p2",  "c2", "a+ b+ a+ b+", "a+ b+"),
    ("IH58", "[4^4]", "pmg", "c2", "a+ b+ a+ b+", "a- b+"),
    ("IH59", "[4^4]", "pgg", "c2", "a+ b+ a+ b+", "b- a-"),
    ("IH60", "[4^4]", "cmm", "c2", "a+ b+ a+ b+", "a- b-"),
    ("IH64", "[4^4]", "pm",  "d1", "a b+ c b-",   "c b- a"),
    ("IH65", "[4^4]", "pmm", "d1", "a b+ c b-",   "a b- c"),
    ("IH66", "[4^4]", "pmg", "d1", "a b+ c b-",   "c b+ a"),
    ("IH67", "[4^4]", "cmm", "d1", "a+ b a- c",   "a+ b c"),
    ("IH68", "[4^4]", "cm",  "d1", "a+ b+ b- a-", "b- a-"),
    ("IH69", "[4^4]", "pmg", "d1", "a+ a- b+ b-", "a+ b+"),
    ("IH70", "[4^4]", "cmm", "d1", "a+ b+ b- a-", "a- b-"),
    ("IH71", "[4^4]", "cmm", "d1", "a+ b+ b- a-", "b+ a+"),
    ("IH72", "[4^4]", "pmm", "d2", "a b a b",     "a b"),
    ("IH74", "[4^4]", "cmm", "d2", "a+ a- a+ a-", "a+"),
    ("IH83", "[6^3]", "cm",   "c1", "a+ b+ c+", "b- a- c-"),
    ("IH84", "[6^3]", "p2",   "c1", "a+ b+ c+", "a+ b+ c+"),
    ("IH85", "[6^3]", "pmg",  "c1", "a+ b+ c+", "a- b+ c+"),
    ("IH86", "[6^3]", "pgg",  "c1", "a+ b+ c+", "b- a- c+"),
    ("IH87", "[6^3]", "cmm",  "c1", "a+ b+ c+", "a- b- c-"),
    ("IH88", "[6^3]", "p6",   "c1", "a+ b+ c+", "b+ a+ c+"),
    ("IH89", "[6^3]", "p3m1", "c3", "a+ a+ a+", "a-"),
    ("IH90", "[6^3]", "p6",   "c3", "a+ a+ a+", "a+"),
    ("IH91", "[6^3]", "cmm",  "d1", "a+ a- b",  "a+ b"),
    ("IH92", "[6^3]", "p31m", "d1", "a b+ b-",  "a b-"),
    ("IH93", "[6^3]", "p6m",  "d3", "a a a",    "a"),
]

GS_IH_LOOKUP = {}
for _ih, _laves, _grp, _ft1, _ts, _as in _GS_RAW_TABLE:
    _key = (_laves, _grp, _ft1, canonicalize_incidence_symbol(_ts, _as))
    assert _key not in GS_IH_LOOKUP, f"Duplicate GS key: {_key} ({_ih} vs {GS_IH_LOOKUP[_key]})"
    GS_IH_LOOKUP[_key] = _ih


def analyze_tiling_topology(L_F, elements, group_name, tiles):
    tri_lookup = {}
    for k, T in enumerate(tiles):
        for q, r, o in T:
            tri_lookup[(lattice_reduce(L_F, (q, r)), o)] = (k, q, r)

    def owner(tri):
        q, r, o = tri
        k, oq, or_ = tri_lookup[(lattice_reduce(L_F, (q, r)), o)]
        return (k, (q - oq, r - or_))

    def tile_tris(tile_id):
        k, (sq, sr) = tile_id
        return [(q + sq, r + sr, o) for q, r, o in tiles[k]]

    T0 = tiles[0]
    T0_id = (0, (0, 0))

    directed_edges = {}
    for q, r, o in T0:
        v = triangle_vertices(q, r, o)
        for i in range(3):
            directed_edges[(v[i], v[(i + 1) % 3])] = (q, r, o)

    boundary_next = {}
    boundary_ext_tri = {}
    for (a, b), (q, r, o) in directed_edges.items():
        if (b, a) not in directed_edges:
            boundary_next[a] = b
            if o == 0:
                if (a, b) == ((q, r), (q + 1, r)):
                    ext = (q, r - 1, 1)
                elif (a, b) == ((q + 1, r), (q, r + 1)):
                    ext = (q, r, 1)
                else:
                    ext = (q - 1, r, 1)
            else:
                if (a, b) == ((q + 1, r), (q + 1, r + 1)):
                    ext = (q + 1, r, 0)
                elif (a, b) == ((q + 1, r + 1), (q, r + 1)):
                    ext = (q, r + 1, 0)
                else:
                    ext = (q, r, 0)
            boundary_ext_tri[(a, b)] = ext

    start = min(boundary_next)
    loop = [start]
    cur = boundary_next[start]
    while cur != start:
        loop.append(cur)
        cur = boundary_next[cur]
    assert len(loop) == len(boundary_next)

    def vertex_degree(v):
        q, r = v
        six = [
            (q, r, 0),
            (q - 1, r, 1),
            (q - 1, r, 0),
            (q - 1, r - 1, 1),
            (q, r - 1, 0),
            (q, r - 1, 1),
        ]
        return len({owner(t) for t in six})

    corners = [i for i, v in enumerate(loop) if vertex_degree(v) >= 3]
    assert len(corners) in (3, 4, 5, 6), f"Unexpected topological valence {len(corners)}"

    top_edges = []
    n_loop = len(loop)
    for ci in range(len(corners)):
        i0 = corners[ci]
        i1 = corners[(ci + 1) % len(corners)]
        ues = []
        idx = i0
        while idx != i1:
            nxt = (idx + 1) % n_loop
            ues.append((loop[idx], loop[nxt]))
            idx = nxt
        nbrs = {owner(boundary_ext_tri[e]) for e in ues}
        assert len(nbrs) == 1, f"Edge split across multiple neighbors: {nbrs}"
        top_edges.append(
            {
                "v_start": loop[i0],
                "v_end": loop[i1],
                "deg_start": vertex_degree(loop[i0]),
                "unit_edges": ues,
                "edge_set": {frozenset(e) for e in ues},
                "neighbor": next(iter(nbrs)),
            }
        )

    k = len(top_edges)
    degs = [e["deg_start"] for e in top_edges]
    laves = LAVES_BY_VERTEX_DEGREES[_canon_cycle(degs)]

    T0_by_M = {}
    for mi in elements:
        img = sorted(apply_matrix_to_triangle(D6[mi], t) for t in T0)
        q0, r0 = min((a, b) for a, b, _ in img)
        T0_by_M[mi] = (tuple(sorted((a - q0, b - r0, s) for a, b, s in img)), q0, r0)

    def syms_to(target_id):
        tgt = tile_tris(target_id)
        tq0, tr0 = min((a, b) for a, b, _ in tgt)
        tgt_norm = tuple(sorted((a - tq0, b - tr0, s) for a, b, s in tgt))
        out = []
        for mi, t_rep in elements.items():
            norm, q0, r0 = T0_by_M[mi]
            if norm == tgt_norm:
                w = (tq0 - q0, tr0 - r0)
                if lattice_contains(L_F, (w[0] - t_rep[0], w[1] - t_rep[1])):
                    out.append((mi, w))
        return out

    def apply_v(mi, w, v):
        Mv = mat_vec(D6[mi], v)
        return (Mv[0] + w[0], Mv[1] + w[1])

    def edge_map(mi, w):
        m = {}
        for j, e in enumerate(top_edges):
            img_set = {
                frozenset((apply_v(mi, w, a), apply_v(mi, w, b)))
                for a, b in e["unit_edges"]
            }
            for jp, ep in enumerate(top_edges):
                if ep["edge_set"] == img_set:
                    vs = apply_v(mi, w, e["v_start"])
                    sign = 1 if vs == ep["v_start"] else -1
                    m[j] = (jp, sign)
                    break
        return m

    stab = syms_to(T0_id)
    stab_maps = [(mi, w, mat_det(D6[mi]), edge_map(mi, w)) for mi, w in stab]
    stab_has_ref = any(det == -1 for _, _, det, _ in stab_maps)
    stab_rot_ord = max(rotation_order(D6[mi]) for mi, _, det, _ in stab_maps if det == 1)
    f_t1 = f"{'d' if stab_has_ref else 'c'}{stab_rot_ord}"

    assert len(elements) == len(tiles) * len(stab), (
        f"Orbit-stabilizer mismatch: |P(F)|={len(elements)}, m_F={len(tiles)}, |F_T1|={len(stab)}"
    )

    nbr_trans = []
    for j, e in enumerate(top_edges):
        syms = syms_to(e["neighbor"])
        assert syms, "No symmetry in F maps T0 to neighboring tile"
        trans = []
        for mi, w in syms:
            det = mat_det(D6[mi])
            for jp, ep in enumerate(top_edges):
                img_set = {
                    frozenset((apply_v(mi, w, a), apply_v(mi, w, b)))
                    for a, b in ep["unit_edges"]
                }
                if img_set == e["edge_set"]:
                    trans.append((jp, det))
                    break
        assert trans, f"Could not match shared edge image on edge {j}"
        nbr_trans.append(trans)

    letters = "abcdef"
    pos_letter = [None] * k
    pos_sign = [None] * k
    rep_edges = []
    next_l = 0
    for j in range(k):
        if pos_letter[j] is not None:
            continue
        l = letters[next_l]
        next_l += 1
        rep_edges.append((l, j))
        undir = any(emap[j][0] == j and emap[j][1] == -1 for _, _, _, emap in stab_maps)
        for _, _, det, emap in stab_maps:
            j2, _ = emap[j]
            pos_letter[j2] = l
            pos_sign[j2] = 0 if undir else (1 if det == 1 else -1)

    tile_str = " ".join(_format_token(pos_letter[j], pos_sign[j]) for j in range(k))
    adj_parts = []
    for l, j in rep_edges:
        entries = set()
        for jp, det in nbr_trans[j]:
            tl = pos_letter[jp]
            if pos_sign[j] == 0 and pos_sign[jp] == 0:
                ts = 0
            elif pos_sign[j] == 0 or pos_sign[jp] == 0:
                raise AssertionError("Undirected edge mapped to directed edge")
            else:
                ts = det * pos_sign[j] * pos_sign[jp]
            entries.add((tl, ts))
        assert len(entries) == 1, f"Inconsistent adjacency for {l}: {entries}"
        tl, ts = next(iter(entries))
        adj_parts.append(_format_token(tl, ts))
    adj_str = " ".join(adj_parts)

    canon_inc = canonicalize_incidence_symbol(tile_str, adj_str)
    ih_type = GS_IH_LOOKUP.get((laves, group_name, f_t1, canon_inc), "UNMAPPED")
    return {
        "laves_type": laves,
        "valence": k,
        "vertex_degrees": degs,
        "induced_tile_group": f_t1,
        "stabilizer_order": len(stab),
        "incidence_symbol": canon_inc,
        "ih_type": ih_type,
    }


def run_ih_tilings_analysis(verify_each=True):
    shapes_out = []
    flat_rows = []
    all_ih_types = set()
    total_distinct = 0
    total_pairs = 0

    for idx, bp in enumerate(HEXIAMONDS):
        shape_id = SHAPE_IDS[idx]
        shape_name = SHAPE_NAMES[shape_id]
        h_label = f"H{idx + 1}"
        is_chiral, _, _ = shape_chirality_sets(bp)

        raw = enumerate_full_symmetry_isohedral_tilings(bp, max_tiles=12)

        by_group_m = defaultdict(dict)
        for rec in raw:
            sig = canonical_tiling_signature(rec["lattice"], rec["tiles"])
            key = (rec["group"], rec["tiles_per_cell"])
            if sig not in by_group_m[key]:
                by_group_m[key][sig] = orient_representative_to_left(bp, rec)

        groups_for_shape = sorted({g for g, _ in by_group_m}, key=lambda g: GROUP_ORDER_INDEX[g])
        total_pairs += len(groups_for_shape)

        group_entries = []
        for g in groups_for_shape:
            m_values = sorted(m for gg, m in by_group_m if gg == g)
            for m_F in m_values:
                sig_map = by_group_m[(g, m_F)]
                ordered_recs = [sig_map[s] for s in sorted(sig_map)]
                distinct_list = []
                ih_set = set()
                laves_set = set()
                ft1_set = set()
                lr_set = set()

                for rec in ordered_recs:
                    if verify_each:
                        verify_rep(rec, bp, refine=1)
                    ch, (m_L, m_R) = chirality_breakdown(bp, rec["tiles"])
                    if ch == "chiral":
                        if g in ("p1", "p2", "p3", "p6"):
                            assert (m_L, m_R) == (m_F, 0), (h_label, g, m_F, m_L, m_R)
                        else:
                            assert m_F % 2 == 0 and (m_L, m_R) == (m_F // 2, m_F // 2), (
                                h_label, g, m_F, m_L, m_R
                            )
                    else:
                        assert (m_L, m_R) == (m_F, 0)

                    topo = analyze_tiling_topology(
                        rec["lattice"], rec["elements"], g, rec["tiles"]
                    )
                    assert topo["ih_type"] != "UNMAPPED", (
                        f"Unmapped IH type for {h_label} {g} m_F={m_F}: {topo}"
                    )

                    ih_set.add(topo["ih_type"])
                    all_ih_types.add(topo["ih_type"])
                    laves_set.add(topo["laves_type"])
                    ft1_set.add(topo["induced_tile_group"])
                    lr_set.add((m_L, m_R))

                    distinct_list.append(
                        {
                            "hnf_lattice": [list(v) for v in rec["lattice"]],
                            "elements": {str(k): list(v) for k, v in sorted(rec["elements"].items())},
                            "tiles": [[list(t) for t in T] for T in rec["tiles"]],
                            "chirality": ch,
                            "m_L": m_L,
                            "m_R": m_R,
                            "laves_type": topo["laves_type"],
                            "vertex_degrees": topo["vertex_degrees"],
                            "induced_tile_group": topo["induced_tile_group"],
                            "incidence_symbol": topo["incidence_symbol"],
                            "ih_type": topo["ih_type"],
                        }
                    )

                assert len(lr_set) == 1
                m_L, m_R = next(iter(lr_set))
                ih_sorted = sorted(ih_set, key=lambda s: int(s[2:]))
                laves_sorted = sorted(laves_set)
                ft1_sorted = sorted(ft1_set)
                total_distinct += len(distinct_list)

                g_meta = GROUP_BY_NAME[g]
                entry = {
                    "hexiamond_index": idx + 1,
                    "hexiamond_code": h_label,
                    "shape_id": shape_id,
                    "shape_name": shape_name,
                    "chirality": "chiral" if is_chiral else "achiral",
                    "group": g,
                    "rotation_order": g_meta["order"],
                    "mirror": g_meta["mirror"],
                    "glide": g_meta["glide"],
                    "orbit_size_mF": m_F,
                    "m_L": m_L,
                    "m_R": m_R,
                    "lr_label": f"({m_L},{m_R})" if is_chiral else "Ach.",
                    "distinct_count": len(distinct_list),
                    "laves_types": laves_sorted,
                    "induced_tile_groups": ft1_sorted,
                    "ih_types": ih_sorted,
                    "distinct_tilings": distinct_list,
                }
                group_entries.append(entry)
                flat_rows.append(entry)

        shapes_out.append(
            {
                "hexiamond_index": idx + 1,
                "hexiamond_code": h_label,
                "shape_id": shape_id,
                "shape_name": shape_name,
                "chirality": "chiral" if is_chiral else "achiral",
                "admitted_groups": groups_for_shape,
                "num_admitted_groups": len(groups_for_shape),
                "num_distinct_tilings": sum(e["distinct_count"] for e in group_entries),
                "entries": group_entries,
            }
        )

    return {
        "summary": {
            "admission_rule": "full_group",
            "total_hexiamonds": len(HEXIAMONDS),
            "total_full_symmetry_pairs": total_pairs,
            "total_group_orbit_rows": len(flat_rows),
            "total_distinct_tilings": total_distinct,
            "realized_ih_types": sorted(all_ih_types, key=lambda s: int(s[2:])),
            "num_realized_ih_types": len(all_ih_types),
        },
        "shapes": shapes_out,
        "rows": flat_rows,
    }


def export_results(data, out_dir="results"):
    os.makedirs(out_dir, exist_ok=True)

    json_path = os.path.join(out_dir, "hexiamond_ih_tilings_summary.json")
    json_payload = {
        "summary": data["summary"],
        "shapes": data["shapes"],
    }
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(json_payload, f, indent=2)

    csv_path = os.path.join(out_dir, "hexiamond_ih_tilings_table.csv")
    fieldnames = [
        "hexiamond_code",
        "shape_name",
        "chirality",
        "group",
        "rotation_order",
        "mirror",
        "glide",
        "orbit_size_mF",
        "m_L",
        "m_R",
        "lr_label",
        "distinct_count",
        "laves_types",
        "induced_tile_groups",
        "ih_types",
    ]
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in data["rows"]:
            w.writerow(
                {
                    "hexiamond_code": r["hexiamond_code"],
                    "shape_name": r["shape_name"],
                    "chirality": r["chirality"],
                    "group": r["group"],
                    "rotation_order": r["rotation_order"],
                    "mirror": "Yes" if r["mirror"] else "No",
                    "glide": "Yes" if r["glide"] else "No",
                    "orbit_size_mF": r["orbit_size_mF"],
                    "m_L": r["m_L"],
                    "m_R": r["m_R"],
                    "lr_label": r["lr_label"],
                    "distinct_count": r["distinct_count"],
                    "laves_types": "; ".join(r["laves_types"]),
                    "induced_tile_groups": "; ".join(r["induced_tile_groups"]),
                    "ih_types": ", ".join(r["ih_types"]),
                }
            )

    tex_path = os.path.join(out_dir, "latex_table4_rows.tex")
    tex_lines = []
    for sh in data["shapes"]:
        entries = sh["entries"]
        h_tex = f"$H_{{{sh['hexiamond_index']}}}$ {sh['shape_name']}"
        for i, r in enumerate(entries):
            name_col = h_tex if i == 0 else ""
            grp_col = f"\\texttt{{{r['group']}}}"
            rot_col = str(r["rotation_order"])
            mir_col = "Yes" if r["mirror"] else "No"
            gl_col = "Yes" if r["glide"] else "No"
            orb_col = str(r["orbit_size_mF"])
            lr_col = r["lr_label"]
            dist_col = str(r["distinct_count"])
            ih_col = ", ".join(f"\\texttt{{{ih}}}" for ih in r["ih_types"])
            tex_lines.append(
                f"{name_col} & {grp_col} & {rot_col} & {mir_col} & {gl_col} & {orb_col} & {lr_col} & {dist_col} & {ih_col} \\\\"
            )
        tex_lines.append("\\midrule")
    if tex_lines[-1] == "\\midrule":
        tex_lines.pop()
    with open(tex_path, "w", encoding="utf-8") as f:
        f.write("\n".join(tex_lines) + "\n")

    return json_path, csv_path, tex_path


def print_summary_table(data):
    header = (
        f"{'Hex':<4} {'Shape':<18} {'Group':<5} {'Rot':>3} {'Mir':<3} {'Gl':<3} "
        f"{'m_F':>3} {'(L,R)':<6} {'Dist':>4} {'Laves':<16} {'F_T1':<5} {'IH Type(s)'}"
    )
    print(header)
    print("-" * len(header) + "-" * 24)
    for r in data["rows"]:
        print(
            f"{r['hexiamond_code']:<4} {r['shape_name']:<18} {r['group']:<5} "
            f"{r['rotation_order']:>3} {('Yes' if r['mirror'] else 'No'):<3} "
            f"{('Yes' if r['glide'] else 'No'):<3} {r['orbit_size_mF']:>3} "
            f"{r['lr_label']:<6} {r['distinct_count']:>4} "
            f"{','.join(r['laves_types']):<16} {','.join(r['induced_tile_groups']):<5} "
            f"{', '.join(r['ih_types'])}"
        )
    s = data["summary"]
    print("-" * len(header) + "-" * 24)
    print(
        f"TOTALS: {s['total_full_symmetry_pairs']} full-symmetry pairs | "
        f"{s['total_group_orbit_rows']} (H_i, G, m_F) rows | "
        f"{s['total_distinct_tilings']} distinct aligned isohedral tilings | "
        f"{s['num_realized_ih_types']} realized IH types"
    )
    print(f"Realized IH types: {', '.join(s['realized_ih_types'])}")


def main():
    t0 = time.time()
    data = run_ih_tilings_analysis(verify_each=True)
    paths = export_results(data, out_dir="results")
    print_summary_table(data)
    print(f"\nExported: {', '.join(paths)} ({time.time() - t0:.1f}s)")


if __name__ == "__main__":
    main()
