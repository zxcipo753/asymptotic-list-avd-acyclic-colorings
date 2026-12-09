#!/usr/bin/env python3
"""Exact finite checks for distinguishing and acyclic list colorings (Python 3.8+)."""
import argparse
import itertools
import json
import math
import os
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
ROOT = Path(__file__).resolve().parents[1]


def require(condition, explanation):
    if not condition:
        raise AssertionError(explanation)


def ceil_log2(x):
    """Smallest n >= 0 with 2**n >= x for x >= 1."""
    n = max(0, x.numerator.bit_length() - x.denominator.bit_length())
    return n + int((1 << n) * x.denominator < x.numerator)


def decimal_upper(x, places=8):
    scale = 10 ** places
    value = math.ceil(x * scale)
    return "{}.{:0{width}d}".format(value // scale, value % scale, width=places)


def calendar(xi, zeta, m, g):
    # K and R are powers of two. Only their exponents are constructed.
    x = ceil_log2(2 / xi)
    all_ranks = (1 << g) - 2
    gamma_prime = 2 * m + 1
    k_exp = 3 * x + 32 * gamma_prime * all_ranks
    r_exp = 2 * k_exp + x + 4
    require(F(1 << x) >= 2 / xi and k_exp - 3*x >= 32*gamma_prime*all_ranks,
            "K lower bound using e < 4")
    require(r_exp - 2*k_exp >= x + 4 and r_exp - k_exp >= x + 4,
            "both calendar ratios")
    small = F(1, 1 << (x + 4))
    require(small < F(1, 4) and small * (1+zeta + (1+zeta)**2/2) < xi/4,
            "resource signal margin")
    require((1+zeta)*(1-xi) + xi/4 < 1-xi/2, "vacancy margin on a real branch")
    # Compare affine functions of R by their constant and linear coefficients.
    t, real_cut, virtual_cut = (4, 2), (50, 20), (70, 20)
    require(all(u > v for u, v in zip(real_cut, (6*t[0]+3, 6*t[1]))),
            "disjoint branch neighborhoods")
    require(all(u > v for u, v in zip(virtual_cut, (2*t[0]+8, 2*t[1]))),
            "virtual return circuit")
    A = tuple(10*(g+2)*x0 for x0 in (74, 20))
    B = tuple((g+1)*x0 for x0 in (74, 20))
    # A*theta_0+B*nu <= (A/(A+1)+B/(B+1))/48 < 1/24.
    # After multiplying out, the strict slack numerator is A+B+2.
    require(all(a+b > 0 for a, b in zip(A, B)), "positive witness exponent slack")
    return {"ceil_log2_two_over_xi": x, "log2_K_bit_length": k_exp.bit_length(),
            "log2_R_bit_length": r_exp.bit_length(), "rank_maximum": g}


def parameters(surplus, m, distinguishing):
    alpha = 1 + min(surplus/2, F(1, 4))
    a = 1 - 1/alpha
    rho, kappa = (1+1/alpha)/2, a/10
    exponent = math.ceil(10*m/(alpha-1))
    sigma = (a/2)**2 / (64 * (4**exponent))
    cx, b0 = 100*m/(1-rho), sigma**2/256
    w, r0 = sigma/(64*m), sigma**2/(100000*m*(1+cx))
    require(alpha*rho**2-1 == (alpha-1)**2/(4*alpha) > 0, "coarse star base")
    require((1+kappa/4)**2/alpha < 1-9*kappa, "uniform sharp pin error allowance")
    require(1/alpha == 1-10*kappa and 1/alpha < rho < 1, "pin and path bases")
    require((1-9*kappa)/(1-7*kappa) <= 1-2*kappa, "factorial Markov ratio")
    require(400 > 3*101 and sum(F(3**j, math.factorial(j)) for j in range(5)) > 10,
            "comparison of exponential and 10**(-k) for log D >= 1")
    require(exponent >= 10*m/(alpha-1) and 0 < sigma < 1, "safe density minorant")

    # The sum over even ranks 4,6,... is a geometric series before truncation.
    even_link_sum = m/(alpha**2-1)
    require(even_link_sum < m/(alpha-1), "rank-independent disjoint-petal budget")
    require((3*a/4)**2 > (a/2)**2 and 8*even_link_sum < 10*m/(alpha-1),
            "inspection success minorant")
    require(F(13, 16)-2*F(1, 32) == F(3, 4) and F(1, 8)/F(1, 3) == F(3, 8),
            "retained roots and original-inspector Markov factor")

    def power_bound(n):
        # log(rho) <= -(1-rho) and e > 2.
        return F(1, 1 << math.floor((1-rho)*n))

    def tail(n):
        return power_bound(n)/(1-rho)

    def tail_with_length(n):
        return power_bound(n-2) * (n/(1-rho) + rho/(1-rho)**2)

    block = 6 * math.ceil(1/(1-rho))
    h = block
    while 4*m*tail_with_length(h) >= b0/40:
        h += block
    ch = 10*m + 4*m*(h*(h+1)//2 - 6)
    B0 = min(w, b0)/40
    epsilon = r0/16
    c = min(epsilon, kappa, sigma, B0/(1+ch))/4096
    u0 = min(epsilon, kappa*c) if distinguishing else epsilon
    gamma, z, eta = u0/8, u0/32, B0/(8*ch)
    g = h
    while (4*m*tail(g-1) >= sigma/40 or 4*m*tail(g) >= z/40
           or 8*m*ch*tail(g) >= B0/8):
        g += block
    xi = min(F(1, 16), gamma/32, eta/32)
    zeta = xi/8
    require(h % 2 == g % 6 == 0 and g >= h >= 6, "cutoff divisibility")
    require(xi+zeta < min(eta, gamma/8) and xi+zeta+gamma/8 < gamma, "vacancy tests")
    require(2*m <= ch and ch*(eta + 8*m*tail(g) + 8*c) < B0/2,
            "opposite vacancy, cycle and new equality certificate margin")
    require(4*m*tail_with_length(h) < b0/40 and 4*m*tail(g-1) < sigma/40
            and 4*m*tail(g) < z/40, "rooted and long two-blank tails")

    pair_ratio = 16*c*max(1/epsilon, 4/kappa)
    require(pair_ratio < F(1, 10) and 4*c < sigma/4 and 16*c/sigma < F(1, 8),
            "both witness thresholds, menu and equality charge")
    original = gamma + 2*z + u0/8
    require(original < u0 and u0 + epsilon + u0/4 < r0, "absolute blank budget")
    if distinguishing:
        require(u0 <= kappa*c and max(gamma, 2*z, u0/8, u0/4) <= kappa*c/4,
                "original and reciprocal relative contributions at every degree >= cD")
        require(original + kappa*c/4 + u0/4 < 2*kappa*c,
                "relative bound at the smallest high degree")
    ratio = 2*r0/sigma
    terms = [8*r0/sigma, 4*m*w/sigma, 8*r0*cx/sigma**2,
             8*b0/sigma**2, 4*m*(1+1/sigma)*ratio/(1-ratio)]
    base = sum(terms)
    require(0 < ratio < 1 and base < F(95, 1000), "base completion charge")
    edge_charge = base + 16*c/sigma
    total_charge = edge_charge + 8*r0/sigma**2  # valid already for D >= 1
    require(total_charge < F(1, 8) < 1, "combined weight-two charges")

    # A finite degree illustrating rounding and the explicit absorption estimates.
    # The separate onset of the fixed-host probability law is asymptotic.
    n = 256
    while True:
        degree = 1 << n
        k_upper = 100*n**3 + 1
        t_upper = math.ceil(200*n**3/kappa) + 1
        if (n*n >= 4*g and 402*k_upper**2 < u0*degree/8
                and t_upper < kappa*c*degree and 12*k_upper < u0*degree/4
                and math.ceil(sigma*degree) <= 3*sigma*degree-4*c*degree-2
                and 32/(u0*degree) < F(1, 10)):
            break
        n *= 2
    require(math.floor((1+surplus)*degree)-4 >= math.ceil(alpha*degree),
            "four lost entries and list rounding")
    require(min(epsilon, kappa*c/4)*degree > 2*k_upper and 2*kappa*c*degree > m+2,
            "extraction and deterministic star gap")
    require(8*10 < 100*2, "simultaneous-event exponent margin")
    return {
        "surplus": str(surplus), "multiplicity": m, "alpha": str(alpha),
        "rho": str(rho), "sharp_coefficient": str(1/alpha),
        "coarse_coefficient": str(alpha*rho**2), "kappa": str(kappa),
        "safe_density_four_power": exponent, "sigma": str(sigma), "C_X": str(cx),
        "even_rank_link_sum_upper": str(even_link_sum),
        "h": h, "g": g, "C_h": ch, "B_0": str(B0), "b_0": str(b0), "square_tolerance": str(w),
        "r_0": str(r0), "epsilon": str(epsilon), "c": str(c), "u0": str(u0), "eta": str(eta),
        "gamma": str(gamma), "z": str(z), "F_moment_ratio_upper": decimal_upper(pair_ratio),
        "base_charge_terms_upper": [decimal_upper(term) for term in terms],
        "xi": str(xi), "zeta": str(zeta), "rounding_example_log2_D": n,
        "base_charge_upper": decimal_upper(base),
        "edge_charge_upper": decimal_upper(edge_charge) if distinguishing else None,
        "total_charge_upper": decimal_upper(total_charge) if distinguishing else None,
        "calendar": calendar(xi, zeta, m, g),
    }


def witness_graph(edges, low_cutoff, orientation=0):
    incident = defaultdict(list)
    for i, (u, v) in enumerate(edges):
        incident[u].append(i)
        incident[v].append(i)
    constraint = [set() for _ in edges]
    witness_roles = Counter()
    comparisons = []
    for i, (u, v) in enumerate(edges):
        if len(incident[u]) != len(incident[v]) or not (2 <= len(incident[u]) < low_cutoff):
            continue
        if (orientation >> len(comparisons)) & 1:
            u, v = v, u
        star = incident[u]
        e = star[(star.index(i)+1) % len(star)]
        witness_roles[e] += 1
        comparisons.append((u, v, e))
        for f in incident[v]:
            if set(edges[e]).isdisjoint(edges[f]):
                constraint[e].add(f)
                constraint[f].add(e)
    require(max(witness_roles.values(), default=0) <= 2, "successor multiplicity")
    require(max(map(len, constraint), default=0) <= 4*low_cutoff, "inequality degree")
    for u, v, e in comparisons:
        require(u in edges[e] and v not in edges[e], "witness belongs to one reduced star")
        for f in incident[v]:
            require(f in constraint[e] or not set(edges[e]).isdisjoint(edges[f]),
                    "every tested color is excluded")
    return comparisons, constraint


def low_star_checks():
    complete = list(itertools.combinations(range(5), 2))
    cases = 0
    max_degree = 0
    for mask in range(1 << len(complete)):
        edges = [edge for i, edge in enumerate(complete) if mask & (1 << i)]
        for orientation in (0, (1 << len(edges))-1):
            _, graph = witness_graph(edges, 4, orientation)
            max_degree = max(max_degree, max(map(len, graph), default=0))
            cases += 1
    k4 = list(itertools.combinations(range(4), 2))
    for direction in range(1 << len(k4)):
        witness_graph(k4, 4, direction)
    branches = 8
    edges = []
    for i in range(branches):
        u, v = 2+2*i, 3+2*i
        edges.extend([(0, u), (u, v), (1, v)])
    comp, graph = witness_graph(edges, 3)
    require(len(comp) == branches, "frozen middle-edge comparisons")
    frozen = {j: j//3 for j in range(len(edges)) if j % 3 != 1}
    for i in range(branches):
        left, central, right = range(3*i, 3*i+3)
        require(right in graph[left], "high--low witness jobs compared")
        for middle in range(branches+2):
            if middle != i:
                coloring = dict(frozen)
                coloring[central] = middle
                u, v = edges[central]
                left_star = {col for job, col in coloring.items() if u in edges[job]}
                right_star = {col for job, col in coloring.items() if v in edges[job]}
                require(len(left_star) == len(right_star) == 2, "proper frozen stars")
                require(left_star == right_star, "middle recoloring cannot distinguish")
    return {"five_vertex_oriented_cases": cases, "orientations_of_K4": 64,
            "maximum_observed_inequality_degree": max_degree,
            "frozen_paths": branches, "outer_pairs_in_F": sum(map(len, graph))//2}


def double_star():
    # Unequal lists and one shared job. Examine every subcoloring of each completion.
    lists = [(0, 1), (0, 2, 3), (1, 2, 4), (0, 2, 4), (1, 2, 3)]
    jobs = (set((0, 1, 2)), set((0, 3, 4)))
    completions = partials = factorials = 0
    for full in itertools.product(*lists):
        if any(len({full[j] for j in star}) != len(star) for star in jobs):
            continue
        completions += 1
        final_intersection = len(set(full[:3]) & {full[j] for j in jobs[1]})
        for mask in range(32):
            old = {j for j in range(5) if (mask >> j) & 1}
            left, right = [sorted((star & old)-{0}) for star in jobs]
            pairs = [(i, j) for i in left for j in right if full[i] == full[j]]
            common = {full[i] for i in left} & {full[j] for j in right}
            require(len(pairs) == len(common), "common colors give unique job pairs")
            for t in (1, 2):
                count = sum(1 for seq in itertools.permutations(pairs, t)
                            if len({job for pair in seq for job in pair}) == 2*t)
                falling = len(common) if t == 1 else len(common)*(len(common)-1)
                require(count == falling, "factorial injection")
                factorials += 1
            blanks = sum(len(star-old) for star in jobs)
            require(final_intersection <= 1+len(common)+blanks, "arbitrary completion intersection")
            partials += 1
    return {"proper_completions": completions, "masked_completions": partials,
            "factorial_identities": factorials}


def reciprocal_checks():
    word_counts = {}
    for n in range(3, 10):
        count = 0
        for palette in itertools.combinations(range(4), 3):
            def extend(word):
                if len(word) == 2*n:
                    if not all(len({word[i], word[(i+1) % (2*n)], word[(i+2) % (2*n)]}) == 3
                               for i in range(2*n)):
                        return 0
                    for i in range(0, 2*n, 2):
                        require(word[(i+1) % (2*n)] == word[(i+4) % (2*n)]
                                and word[(i+3) % (2*n)] == word[i], "reciprocal identities")
                    return 1
                return sum(extend(word + (label,)) for label in palette if label not in word[-2:])
            count += extend(())
        require(count == (24 if n % 3 == 0 else 0), "cyclic total word count")
        word_counts[str(n)] = count
    path_colorings = maximum = 0
    for word in itertools.product(range(4), repeat=7):
        if any(len(set(word[i:i+3])) != 3 for i in range(5)):
            continue
        edges = word[1::2]
        vertices = word[::2]
        load = [0]*len(edges)
        for i in range(len(edges)-1):
            if edges[i] == vertices[i+2] and edges[i+1] == vertices[i]:
                load[i] += 1
                load[i+1] += 1
        maximum = max(maximum, max(load))
        path_colorings += 1
    require(maximum == 2, "two reciprocal partners attained")
    for k in range(1, 51):
        for marked in range(12*k, 12*k+16):
            require((marked+1)//2-3*(k-1) >= F(marked, 4), "ordered disjoint extraction")
    return {"total_words_by_cycle_length": word_counts, "proper_path_colorings": path_colorings,
            "largest_realized_overlap": maximum, "extraction_integer_cases": 800}


def branching_reciprocity():
    # Each end of the central job has two potential partners. Enumerate all proper
    # total four-color assignments by choosing the central triple and then leaves.
    counts = Counter()
    labels = set(range(4))
    for u, root_color, v in itertools.permutations(range(4), 3):
        def choices(own, other):
            spare = sorted(labels-{own, root_color})
            for arms in itertools.permutations(spare):
                for leaves in itertools.product(*(sorted(labels-{own, arm}) for arm in arms)):
                    yield sum(arm == other and leaf == root_color for arm, leaf in zip(arms, leaves))
        for a, b in itertools.product(choices(u, v), choices(v, u)):
            require(a <= 1 and b <= 1, "multiple candidates at each meeting end")
            counts[a+b] += 1
    require(max(counts) == 2 and min(counts) == 0, "sharp overlap on branching stars")

    # Two old witnesses share job 1, and a different old job survives both erasures.
    edges = [(i, i+1) for i in range(4)]
    phi = [0, 2, 1, 3, 2]
    colored = [1, 0, 4, 0]
    comparisons, Fgraph = witness_graph(edges, 3, orientation=1)
    require(all(colored[e] != phi[v] for u, v, e in comparisons), "static list deletions")
    require(all(phi[u] != phi[v] and colored[i] not in (phi[u], phi[v])
                for i, (u, v) in enumerate(edges)), "total properness at vertices")
    require(all(a != b for a, b in zip(colored, colored[1:])), "proper edges")
    equal = {(i, j) for i, neighbors in enumerate(Fgraph) for j in neighbors
             if i < j and colored[i] == colored[j]}
    reciprocal = {(i, i+1) for i in range(3)
                  if colored[i] == phi[i+2] and colored[i+1] == phi[i]}
    require(equal == {(1, 3)} and reciprocal == {(0, 1)}, "overlapping certificates")
    erased = {e for pair in equal | reciprocal for e in pair}
    survivors = set(range(4))-erased
    require(survivors == {2}, "whole-pair erasure with one shared pin")
    return {"central_partner_counts": {str(k): counts[k] for k in sorted(counts)},
            "branching_total_colorings": sum(counts.values()),
            "shared_certificate_jobs": len(erased), "simultaneous_survivors": len(survivors)}


def bundle_successors():
    possible = list(itertools.combinations(range(4), 2))
    comparisons = dipoles = 0
    for sizes in itertools.product(range(3), repeat=len(possible)):
        copies = [edge for edge, size in zip(possible, sizes) for _ in range(size)]
        incident = defaultdict(list)
        neighbors = defaultdict(set)
        bundles = defaultdict(list)
        for j, (x, y) in enumerate(copies):
            incident[x].append(j)
            incident[y].append(j)
            neighbors[x].add(y)
            neighbors[y].add(x)
            bundles[x, y].append(j)
        roles = Counter()
        constraints = defaultdict(set)
        for (u, v), common in bundles.items():
            if len(incident[u]) != len(incident[v]):
                continue
            if len(neighbors[u]) == 1:
                require(set(incident[u]) == set(incident[v]) == set(common), "dipole obstruction")
                dipoles += 1
                continue
            order = sorted(neighbors[u])
            successor = order[(order.index(v)+1) % len(order)]
            witness = bundles[tuple(sorted((u, successor)))][0]
            roles[witness] += 1
            for partner in incident[v]:
                if set(copies[witness]).isdisjoint(copies[partner]):
                    constraints[witness].add(partner)
                    constraints[partner].add(witness)
                require(partner in constraints[witness] or
                        not set(copies[witness]).isdisjoint(copies[partner]), "protected bundle")
            require(witness not in common and v not in copies[witness], "witness outside entire bundle")
            comparisons += 1
        require(max(roles.values(), default=0) <= 2 and max(map(len, constraints.values()), default=0) <= 4*7,
                "bundle role and degree bounds for cutoff seven")
    return {"four_vertex_multiplicity_patterns": 3**len(possible),
            "protected_equal_degree_comparisons": comparisons, "dipole_occurrences": dipoles}


def add_subset_mass(counter, mask, mass):
    subset = mask
    while True:
        counter[subset] += mass
        if subset == 0:
            return
        subset = (subset-1) & mask


def class_law(m, second_size=None):
    n = m if second_size is None else second_size
    den = 4*m+1
    p = F(1, den)
    # Two labels on parallel copies, possibly with different lists. Inspect copy zero.
    def outcomes(size):
        return [(-1, den-size)] + [(copy, 1) for copy in range(size)]
    real_mass, raw_mass, filtered_mass = Counter(), Counter(), Counter()
    job_degree, resource_degree = Counter(), Counter()
    losses = outcomes_checked = 0
    for (x, xw), (y, yw) in itertools.product(outcomes(m), outcomes(n)):
        first = 1 << x if x >= 0 else 0
        second = 1 << (m+y) if y >= 0 else 0
        real = first | second
        real_weight = xw*yw
        add_subset_mass(real_mass, real, real_weight)
        job_degree[int(x == 0)+int(y == 0)] += real_weight
        resource_degree[int(x >= 0)] += real_weight
        for ix, iy in itertools.product((0, 1), repeat=2):
            inspection = ix | (iy << m)
            kept = (ix if x < 0 else 0) | ((iy if y < 0 else 0) << m)
            weight = real_weight*(1 if ix else den-1)*(1 if iy else den-1)
            add_subset_mass(raw_mass, real | inspection, weight)
            add_subset_mass(filtered_mass, real | kept, weight)
            losses += weight*(ix*int(x >= 0) + iy*int(y >= 0))
            outcomes_checked += 1
    require(real_mass[0] == den**2 and raw_mass[0] == filtered_mass[0] == den**4,
            "normalization of the three laws")
    require(F(losses, den**4) == (m+n)*p*p, "occupied-class inspector loss")
    for j in range(3):
        require(F(job_degree[j], den**2) == math.comb(2, j)*p**j*(1-p)**(2-j),
                "independent class contributions to the specified job")
    require(F(resource_degree[1], den**2) == m*p, "endpoint/color Bernoulli mean")
    incompatible = 0
    for mask in range(1 << (m+n)):
        s = bin(mask).count("1")
        realizable = (bin(mask & ((1 << m)-1)).count("1") <= 1 and
                      bin(mask >> m).count("1") <= 1)
        prob = F(real_mass[mask], den**2)
        require(prob == (p**s if realizable else 0), "full real inclusion law")
        require(max(raw_mass[mask], filtered_mass[mask]) <= den**4*(2*p)**s,
                "inspector union inclusion bound")
        if not realizable:
            incompatible += 1
            require(filtered_mass[mask] == 0, "no parallel partners after filtering")
    return {"multiplicity": m, "class_sizes": [m, n], "p": str(p), "outcomes": outcomes_checked,
            "all_pin_sets": 1 << (m+n), "incompatible_pin_sets": incompatible,
            "mean_discarded_inspections": str(F(losses, den**4))}


def cycles_through_vertices(vertices):
    """Enumerate each undirected Hamilton cycle of a given vertex set once."""
    first = vertices[0]
    for rest in itertools.permutations(vertices[1:]):
        if rest[0] < rest[-1]:
            yield (first,) + rest


def parallel_links():
    pairs = list(itertools.combinations(range(6), 2))
    pair_id = {pair: i for i, pair in enumerate(pairs)}
    rows = []
    for rank in (4, 6):
        links = defaultdict(set)
        conflicts = 0
        for vertices in itertools.combinations(range(6), rank):
            for cycle in cycles_through_vertices(vertices):
                edge_ids = [pair_id[tuple(sorted((cycle[i-1], cycle[i])))] for i in range(rank)]
                for copies in itertools.product((0, 1), repeat=rank):
                    for start in (0, 1):
                        # (underlying pair, copy, color) packed as 4*pair+2*copy+color.
                        pins = [4*edge + 2*copy + ((start+i) % 2)
                                for i, (edge, copy) in enumerate(zip(edge_ids, copies))]
                        for i, root in enumerate(pins):
                            links[tuple(sorted(pins[:i]+pins[i+1:]))].add(root)
                        conflicts += 1
        for alternatives in links.values():
            identities = {(root//4, root % 2) for root in alternatives}
            require(len(alternatives) == 2 and len(identities) == 1,
                    "only different copies of the same endpoint pair/color share a petal")
        rows.append({"rank": rank, "alternating_conflicts": conflicts,
                     "distinct_petals": len(links), "realizable_common_links": 0})
    return rows


def traced_bridges(m):
    comparisons = 0
    for n in (4, 6, 8):
        # Root edge has one copy. Every other side of the n-gon has m copies.
        bundles = [[(i, j) for j in range(1 if i == 0 else m)] for i in range(n)]
        for hole in range(1, n):
            for phase in (0, 1):
                labels = [(phase+i) % 2 for i in range(n)]
                old = {bundles[i][0]: labels[i] for i in range(1, n) if i != hole}
                formerly = {}
                for (i, copy), col in old.items():
                    formerly[i, col] = (i+1) % n
                    formerly[(i+1) % n, col] = i

                def trace(start):
                    vertex, needed = start, 1-phase
                    visited = {vertex}
                    while (vertex, needed) in formerly:
                        vertex = formerly[vertex, needed]
                        require(vertex not in visited, "old trace is a simple path")
                        visited.add(vertex)
                        needed = 1-needed
                    return vertex, needed

                left, right = trace(0), trace(1)
                ends = {left[0], right[0]}
                closing = {edge for bundle in bundles[1:] for edge in bundle
                           if edge not in old and {edge[0], (edge[0]+1) % n} == ends
                           and left[1] == right[1]}
                # Independent enumeration of every locally possible copy on each side.
                candidates = []
                for i in range(1, n):
                    accepted = []
                    for job in bundles[i]:
                        fixed = old.get(job)
                        if fixed is not None:
                            if fixed == labels[i]:
                                accepted.append(job)
                        elif all((v, labels[i]) not in formerly for v in (i, (i+1) % n)):
                            accepted.append(job)
                    candidates.append(accepted)
                geometric = set()
                for traversal in itertools.product(*candidates):
                    blanks = [edge for edge in traversal if edge not in old]
                    if len(blanks) == 1:
                        geometric.add(blanks[0])
                require(closing == geometric == set(bundles[hole]), "all m possible closing bridges")
                comparisons += 1
    return {"multiplicity": m, "trace_vs_cycle_enumerations": comparisons,
            "max_opposites_per_square_side_label": m, "max_closing_bridges": m}


def matchings(vertices):
    return [tuple(sorted((e, f))) for e, f in itertools.combinations(
        itertools.combinations(vertices, 2), 2) if set(e).isdisjoint(f)]


def square(first, second):
    if len(first) != 2 or len(second) != 2:
        return False
    edges = list(first) + list(second)
    degrees = Counter(v for edge in edges for v in edge)
    return len(set(edges)) == 4 and len(degrees) == 4 and all(d == 2 for d in degrees.values())


def k4_search(limit):
    jobs = [edge for edge in itertools.combinations(range(4), 2) for _ in range(2)]
    classes = []
    nodes = 0

    def extend(index):
        nonlocal nodes
        nodes += 1
        if index == len(jobs):
            return tuple(tuple(group) for group in classes)
        edge = jobs[index]
        # Existing colors and the first unused color exhaust partitions up to renaming.
        for group in classes:
            if any(not set(edge).isdisjoint(other) for other in group):
                continue
            group.append(edge)
            if not any(square(group, other) for other in classes if other is not group):
                answer = extend(index+1)
                if answer is not None:
                    return answer
            group.pop()
        if len(classes) < limit:
            classes.append([edge])
            answer = extend(index+1)
            if answer is not None:
                return answer
            classes.pop()
        return None

    return extend(0), nodes


def complete_multigraphs():
    edges4 = list(itertools.combinations(range(4), 2))
    types = matchings(range(4))
    branches = 0
    for typ in types:
        columns = [(edge,) for edge in edges4] + [typ]
        for mu in (1, 2, 3, 5):
            # Fractional cover LP: min sum x_C, sum_{C contains e} x_C >= mu.
            primal = {col: (mu if col == typ or col[0] not in typ else 0) for col in columns}
            dual = {e: (F(1, 2) if e in typ else F(1)) for e in edges4}
            require(all(sum(primal[col] for col in columns if e in col) == mu for e in edges4),
                    "fractional cover primal feasible")
            require(all(sum(dual[e] for e in col) <= 1 for col in columns), "dual feasible")
            require(sum(primal.values()) == mu*sum(dual.values()) == 5*mu, "zero LP gap")
            branches += 1
    require(all(square(x, y) for x, y in itertools.combinations(types, 2)),
            "incompatible doubleton types")
    impossible, nodes9 = k4_search(9)
    possible, nodes10 = k4_search(10)
    require(impossible is None and possible is not None and len(possible) == 10, "exact K4 search")
    require(Counter(e for group in possible for e in group) == Counter({e: 2 for e in edges4}),
            "ten-color certificate covers both copies")
    require(not any(square(x, y) for x, y in itertools.combinations(possible, 2)),
            "ten-color certificate alternating-square check")

    edges5 = frozenset(itertools.combinations(range(5), 2))
    types5 = matchings(range(5))
    partitions = []

    def decompose(unused, parts):
        if not unused:
            partitions.append(tuple(parts))
            return
        first = min(unused)
        for pair in types5:
            if first in pair and set(pair) <= unused:
                decompose(unused.difference(pair), parts+[pair])

    decompose(edges5, [])
    require(len(partitions) == 6 and len({frozenset(p) for p in partitions}) == 6,
            "six labeled K5 near-one-factorizations up to order of the classes")
    for parts in partitions:
        require(len(parts) == 5 and all(len(set(sum(pair, ()))) == 4 for pair in parts),
                "five proper two-edge classes")
        require(not any(square(x, y) for x, y in itertools.combinations_with_replacement(parts, 2)),
                "all repeated-layer color pairs lack a square")
        holes = [tuple(set(range(5))-set(sum(pair, ()))) for pair in parts]
        require(len(set(holes)) == 5, "distinct uncovered vertices")
    return {"K4_LP_primal_dual_certificates": branches, "K4_doubleton_types": len(types),
            "K4_mu2_search": {"nine_colors": False, "ten_colors": True,
                              "nodes_nine": nodes9, "nodes_ten": nodes10},
            "K5_matching_types": len(types5), "K5_decompositions": len(partitions),
            "K5_two_layer_type_pairs_checked": 6*15}


def loose_tree(r, depth):
    incident = defaultdict(dict)
    edges = []
    level = [()]
    pair_owner = {}
    for step in range(depth):
        children = []
        for word in level:
            new = [word+(letter,) for letter in range(r-1)]
            edge = (word,) + tuple(new)
            index = len(edges)
            edges.append(edge)
            for vertex in edge:
                require(step % 2 not in incident[vertex], "color class is a matching")
                incident[vertex][step % 2] = index
            for pair in itertools.combinations(edge, 2):
                key = frozenset(pair)
                require(key not in pair_owner, "pair codegree at most one")
                pair_owner[key] = index
            children.extend(new)
        level = children
    traces = set()

    def walk(vertex, vertices, jobs):
        if len(jobs) == depth:
            traces.add((vertices, jobs))
            return
        job = incident[vertex].get(len(jobs) % 2)
        if job is None or job in jobs:
            return
        for exit_vertex in edges[job]:
            if exit_vertex not in vertices:
                walk(exit_vertex, vertices+(exit_vertex,), jobs+(job,))

    walk((), ((),), ())
    require(len(traces) == len(level) == (r-1)**depth, "alternating trace count")
    require({vertices[-1] for vertices, _ in traces} == set(level), "every leaf reached")
    return {"rank": r, "depth": depth, "edges": len(edges),
            "vertices": len(incident), "different_traces": len(traces)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default=str(ROOT / "verification_summary.json"),
                        help="JSON output path, or - for standard output")
    args = parser.parse_args()
    simple = [parameters(F(e), 1, True) for e in ("1", "1/2", "1/4", "1/10")]
    multi = [parameters(F(e), m, False) for m in (2, 3, 5) for e in ("1/2", "1/4", "1/10")]
    result = {
        "simple_parameters": simple, "multigraph_parameters": multi,
        "joint_class_and_inspection_laws": [class_law(m) for m in (2, 3, 5)],
        "unequal_class_laws": [class_law(m, m-1) for m in (2, 3, 5)],
        "branching_reciprocity": branching_reciprocity(), "bundle_successors": bundle_successors(),
        "realizable_links": parallel_links(), "closing_bridges": [traced_bridges(m) for m in (2, 3, 5)],
        "low_stars": low_star_checks(), "large_star_identities": double_star(),
        "reciprocal_pairs": reciprocal_checks(), "complete_multigraphs": complete_multigraphs(),
        "loose_trees": [loose_tree(r, d) for r in (3, 4) for d in (3, 4, 5)],
    }
    report = json.dumps(result, indent=2, sort_keys=True, ensure_ascii=True) + "\n"
    if args.output == "-":
        print(report, end="")
    else:
        Path(args.output).write_bytes(report.encode("ascii"))


if __name__ == "__main__":
    main()
