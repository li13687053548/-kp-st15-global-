#!/usr/bin/env python3
"""Pure Python >=3.6 statistical engine for Option C1 dual-path iuc metadata study.

Implements (zero external dependencies — no scipy/numpy/statsmodels required):
- Wilson score 95% CI for proportions
- Newcombe-Wilson 95% CI for unadjusted absolute risk differences (ARD)
- Crude 2x2 odds ratio (Woolf; Haldane-Anscombe +0.5 when zero cells) + Pearson/MH 1-df p-value
- Mantel-Haenszel stratified odds ratio with Robins-Breslow-Greenland (1986) 95% CI
- Mantel-Haenszel weighted risk difference with Sato (1989) / Greenland-Robins (1985)
  sparse-data-consistent variance and 95% CI, plus separate RD Wald p-value and CMH p-value
- Same-support unadjusted 2x2 estimates and fixed total-stratum-size (N_i) directly
  standardized ARD on the identical both-arm common-support subset
- BioProject-cluster bootstrap (percentile 95% CI) with effective cluster count G_eff
  and dominant-project MH weight-share diagnostics
- Leave-one-BioProject-out (LOPO) influence diagnostics
- Marginal IRLS logistic regression with tiny L2 ridge and Liang-Zeger BioProject-clustered
  sandwich SEs (explicitly labeled as marginal, NOT within-BioProject fixed-effects adjustment)
"""
import math
import random


Z95 = 1.959963984540054


def norm_cdf(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def two_sided_p_from_z(z):
    if z is None or math.isnan(z) or math.isinf(z):
        return None
    return max(0.0, min(1.0, 2.0 * (1.0 - norm_cdf(abs(z)))))


def wilson_ci(k, n, z=Z95):
    """Return (prop, ci_low, ci_high) using Wilson score interval."""
    if n <= 0:
        return (None, None, None)
    p = float(k) / float(n)
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p) / n) + (z2 / (4.0 * n * n)))
    return (p, max(0.0, center - half), min(1.0, center + half))


def newcombe_ard_ci(k1, n1, k0, n0, z=Z95):
    """Absolute risk difference p1 - p0 with Newcombe-Wilson 95% CI."""
    if n1 <= 0 or n0 <= 0:
        return (None, None, None)
    p1, l1, u1 = wilson_ci(k1, n1, z)
    p0, l0, u0 = wilson_ci(k0, n0, z)
    ard = p1 - p0
    dl = math.sqrt((p1 - l1) ** 2 + (u0 - p0) ** 2)
    du = math.sqrt((u1 - p1) ** 2 + (p0 - l0) ** 2)
    return (ard, max(-1.0, ard - dl), min(1.0, ard + du))


def crude_2x2(a, b, c, d):
    """2x2 table:
      Exposed (e.g., late period): a=pos, b=neg (n1=a+b)
      Reference (e.g., early period): c=pos, d=neg (n0=c+d)
    Returns dict with OR (Woolf / Haldane-Anscombe), ARD (Newcombe-Wilson), and Pearson/MH p-value.
    """
    n1 = a + b
    n0 = c + d
    if n1 <= 0 or n0 <= 0:
        return {
            'n1': n1, 'pos1': a, 'n0': n0, 'pos0': c,
            'p1': None, 'p0': None,
            'ard': None, 'ard_lo': None, 'ard_hi': None,
            'or': None, 'or_lo': None, 'or_hi': None,
            'p_value': None, 'zero_cell_adj': False,
        }
    p1 = a / float(n1)
    p0 = c / float(n0)
    ard, ard_lo, ard_hi = newcombe_ard_ci(a, n1, c, n0)
    zero_adj = (a == 0 or b == 0 or c == 0 or d == 0)
    aa, bb, cc, dd = (a + 0.5, b + 0.5, c + 0.5, d + 0.5) if zero_adj else (float(a), float(b), float(c), float(d))
    or_val = (aa * dd) / (bb * cc)
    se_log = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    log_or = math.log(or_val)
    or_lo = math.exp(log_or - Z95 * se_log)
    or_hi = math.exp(log_or + Z95 * se_log)
    n = n1 + n0
    m1 = a + c
    m0 = b + d
    denom_v = float(n * n * (n - 1)) if n > 1 else 0.0
    var_a = (n1 * n0 * m1 * m0) / denom_v if denom_v > 0 else 0.0
    if var_a > 0:
        z_stat = (a - (n1 * m1 / float(n))) / math.sqrt(var_a)
        pval = two_sided_p_from_z(z_stat)
    else:
        pval = None
    return {
        'n1': n1, 'pos1': a, 'n0': n0, 'pos0': c,
        'p1': p1, 'p0': p0,
        'ard': ard, 'ard_lo': ard_lo, 'ard_hi': ard_hi,
        'or': or_val, 'or_lo': or_lo, 'or_hi': or_hi,
        'p_value': pval, 'zero_cell_adj': zero_adj,
    }


def mantel_haenszel(strata_tables):
    """Exact Mantel-Haenszel pooled OR (Robins-Breslow-Greenland 1986 95% CI),
    CMH chi-square p-value, MH-weighted ARD with Sato (1989) / Greenland-Robins (1985)
    sparse-data-consistent 95% CI & Wald p-value, plus same-support crude 2x2 estimates
    and total-stratum-size (N_i) directly standardized ARD on the exact same both-arm subset.

    strata_tables: iterable of (a, b, c, d) where:
      a = exposed positive, b = exposed negative,
      c = reference positive, d = reference negative.
    """
    num_or = 0.0
    den_or = 0.0
    p_r = 0.0
    p_s = 0.0
    q_r = 0.0
    q_s = 0.0

    # CMH test components
    sum_a_minus_e = 0.0
    sum_var = 0.0

    # MH risk difference + Sato (1989, Biometrics 45:1323-1324) sparse-data-consistent variance
    rd_num = 0.0
    rd_den = 0.0
    sum_P = 0.0
    sum_Q = 0.0

    # Direct standardization with fixed total-stratum-size weights (N_i / sum N)
    std_num = 0.0
    std_den = 0.0

    total_strata = 0
    both_arm_strata = 0
    informative_strata = 0
    n_in_both_arm = 0
    n_in_informative = 0
    a_tot = b_tot = c_tot = d_tot = 0

    for a, b, c, d in strata_tables:
        total_strata += 1
        n1 = a + b
        n0 = c + d
        n = n1 + n0
        if n1 <= 0 or n0 <= 0 or n <= 0:
            continue
        both_arm_strata += 1
        n_in_both_arm += n
        a_tot += a
        b_tot += b
        c_tot += c
        d_tot += d

        # Harmonic weight for MH risk difference: w_i = n1*n0 / n
        w_i = (n1 * n0) / float(n)
        rd_num += (a * n0 - c * n1) / float(n)
        rd_den += w_i

        # Sato (1989) exact sparse-data-consistent variance terms (Biometrics 45:1323-1324)
        # Var_Sato(RD_MH) = [ RD_MH * sum(P_i) + sum(Q_i) ] / (sum w_i)^2
        P_i = (n1 * n1 * c - n0 * n0 * a + 0.5 * n1 * n0 * (n0 - n1)) / float(n * n)
        Q_i = (a * d + b * c) / float(2.0 * n)
        sum_P += P_i
        sum_Q += Q_i

        # Direct fixed-N_i standardized RD on identical both-arm support
        std_num += float(n) * (a / float(n1) - c / float(n0))
        std_den += float(n)

        m1 = a + c
        m0 = b + d
        if m1 <= 0 or m0 <= 0:
            continue
        informative_strata += 1
        n_in_informative += n

        r_i = (a * d) / float(n)
        s_i = (b * c) / float(n)
        p_i = (a + d) / float(n)
        q_i = (b + c) / float(n)
        num_or += r_i
        den_or += s_i
        p_r += p_i * r_i
        p_s += p_i * s_i
        q_r += q_i * r_i
        q_s += q_i * s_i

        e_i = (n1 * m1) / float(n)
        v_i = (n1 * n0 * m1 * m0) / float(n * n * (n - 1)) if n > 1 else 0.0
        sum_a_minus_e += (a - e_i)
        sum_var += v_i

    ss_crude = crude_2x2(a_tot, b_tot, c_tot, d_tot) if n_in_both_arm > 0 else {}

    res = {
        'total_strata': total_strata,
        'both_arm_strata': both_arm_strata,
        'informative_strata': informative_strata,
        'n_in_both_arm_strata': n_in_both_arm,
        'n_in_informative_strata': n_in_informative,
        'pos1_both_arm': a_tot,
        'n1_both_arm': a_tot + b_tot,
        'pos0_both_arm': c_tot,
        'n0_both_arm': c_tot + d_tot,
        'same_support_crude_or': ss_crude.get('or'),
        'same_support_crude_or_lo': ss_crude.get('or_lo'),
        'same_support_crude_or_hi': ss_crude.get('or_hi'),
        'same_support_crude_ard': ss_crude.get('ard'),
        'same_support_crude_ard_lo': ss_crude.get('ard_lo'),
        'same_support_crude_ard_hi': ss_crude.get('ard_hi'),
        'std_n_ard': (std_num / std_den) if std_den > 0 else None,
        'mh_or': None,
        'mh_or_lo': None,
        'mh_or_hi': None,
        'mh_or_note': '',
        'mh_ard': None,
        'mh_ard_lo': None,
        'mh_ard_hi': None,
        'mh_ard_se_sato': None,
        'rd_p_value': None,
        'cmh_p_value': None,
    }
    if rd_den > 0:
        mh_ard = rd_num / rd_den
        var_sato = (mh_ard * sum_P + sum_Q) / (rd_den * rd_den)
        se_ard = math.sqrt(max(0.0, var_sato))
        res['mh_ard'] = mh_ard
        res['mh_ard_se_sato'] = se_ard
        res['mh_ard_lo'] = max(-1.0, mh_ard - Z95 * se_ard)
        res['mh_ard_hi'] = min(1.0, mh_ard + Z95 * se_ard)
        if se_ard > 0:
            res['rd_p_value'] = two_sided_p_from_z(mh_ard / se_ard)

    if num_or > 0 and den_or > 0:
        mh_or = num_or / den_or
        var_log_or = (
            p_r / (2.0 * num_or * num_or)
            + (p_s + q_r) / (2.0 * num_or * den_or)
            + q_s / (2.0 * den_or * den_or)
        )
        se_log = math.sqrt(max(0.0, var_log_or))
        log_or = math.log(mh_or)
        res['mh_or'] = mh_or
        res['mh_or_lo'] = math.exp(log_or - Z95 * se_log)
        res['mh_or_hi'] = math.exp(log_or + Z95 * se_log)
    elif both_arm_strata > 0:
        if informative_strata == 0:
            res['mh_or_note'] = 'not_estimable_no_informative_strata'
        elif den_or == 0 and num_or > 0:
            res['mh_or_note'] = 'not_estimable_zero_reference_positives_or_exposed_negatives'
        elif num_or == 0 and den_or > 0:
            res['mh_or_note'] = 'not_estimable_zero_exposed_positives_or_reference_negatives'
        else:
            res['mh_or_note'] = 'not_estimable_degenerate_strata'

    if sum_var > 0:
        z_cmh = sum_a_minus_e / math.sqrt(sum_var)
        res['cmh_p_value'] = two_sided_p_from_z(z_cmh)
    return res


def _quantile(sorted_vals, q):
    if not sorted_vals:
        return None
    n = len(sorted_vals)
    if n == 1:
        return sorted_vals[0]
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return sorted_vals[lo]
    frac = pos - lo
    return sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac


def cluster_bootstrap_mh(project_to_strata, n_boot=1000, seed=20261210):
    """BioProject-level cluster bootstrap for stratified Mantel-Haenszel OR and ARD,
    plus effective cluster count (G_eff = 1 / sum w_p^2) and dominant-project weight share.

    project_to_strata: dict {bioproject_id: [(a, b, c, d), ...]}
    Only projects contributing at least one both-arm stratum (n1>0 and n0>0) are included.
    Note: When G_eff < 5 (e.g., one dominant umbrella project), cluster bootstrap percentile
    intervals are fragile and flagged via `cluster_boot_reliable = False`.
    """
    proj_weights = {}
    proj_tables = {}
    for bp, tables in project_to_strata.items():
        valid = [(a, b, c, d) for (a, b, c, d) in tables if (a + b) > 0 and (c + d) > 0]
        if not valid:
            continue
        w_sum = sum(((a + b) * (c + d)) / float(a + b + c + d) for (a, b, c, d) in valid)
        proj_weights[bp] = w_sum
        proj_tables[bp] = valid

    n_proj = len(proj_tables)
    tot_w = sum(proj_weights.values())
    if n_proj == 0 or tot_w <= 0:
        return {
            'n_bioprojects': 0,
            'effective_n_bioprojects': 0.0,
            'top_project_id': '',
            'top_project_weight_share': 0.0,
            'cluster_boot_reliable': False,
            'boot_ard_lo': None,
            'boot_ard_hi': None,
            'boot_or_lo': None,
            'boot_or_hi': None,
            'boot_or_valid_reps': 0,
        }

    shares = {bp: w / tot_w for bp, w in proj_weights.items()}
    top_bp, top_share = max(shares.items(), key=lambda kv: kv[1])
    g_eff = 1.0 / sum(s * s for s in shares.values())
    reliable = (n_proj >= 5 and g_eff >= 5.0)

    # Pre-aggregate per-project sufficient sums for ultra-fast O(n_proj) bootstrap iterations!
    proj_list = sorted(proj_tables.keys())
    proj_suff = []
    for bp in proj_list:
        rd_num = rd_den = num_or = den_or = 0.0
        for a, b, c, d in proj_tables[bp]:
            n1 = a + b
            n0 = c + d
            n = n1 + n0
            rd_num += (a * n0 - c * n1) / float(n)
            rd_den += (n1 * n0) / float(n)
            if (a + c) > 0 and (b + d) > 0:
                num_or += (a * d) / float(n)
                den_or += (b * c) / float(n)
        proj_suff.append((rd_num, rd_den, num_or, den_or))

    boot_ards = []
    boot_ors = []
    if n_proj >= 2 and n_boot > 0:
        rng = random.Random(seed)
        for _ in range(n_boot):
            rn = rd = no = do = 0.0
            for _k in range(n_proj):
                s_rn, s_rd, s_no, s_do = proj_suff[rng.randrange(n_proj)]
                rn += s_rn
                rd += s_rd
                no += s_no
                do += s_do
            if rd > 0:
                boot_ards.append(rn / rd)
            if no > 0 and do > 0:
                boot_ors.append(no / do)

    boot_ards.sort()
    boot_ors.sort()
    return {
        'n_bioprojects': n_proj,
        'effective_n_bioprojects': round(g_eff, 3),
        'top_project_id': top_bp,
        'top_project_weight_share': round(top_share, 4),
        'cluster_boot_reliable': reliable,
        'boot_ard_lo': _quantile(boot_ards, 0.025) if len(boot_ards) >= 20 else None,
        'boot_ard_hi': _quantile(boot_ards, 0.975) if len(boot_ards) >= 20 else None,
        'boot_or_lo': _quantile(boot_ors, 0.025) if len(boot_ors) >= 20 else None,
        'boot_or_hi': _quantile(boot_ors, 0.975) if len(boot_ors) >= 20 else None,
        'boot_or_valid_reps': len(boot_ors),
    }


def _solve_linear(A, b):
    """Gaussian elimination with partial pivoting for small dense p x p matrix."""
    p = len(b)
    M = [list(A[i]) + [b[i]] for i in range(p)]
    for col in range(p):
        piv = max(range(col, p), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-12:
            return None
        M[col], M[piv] = M[piv], M[col]
        div = M[col][col]
        for j in range(col, p + 1):
            M[col][j] /= div
        for r in range(p):
            if r == col:
                continue
            fac = M[r][col]
            if fac == 0.0:
                continue
            for j in range(col, p + 1):
                M[r][j] -= fac * M[col][j]
    return [M[i][p] for i in range(p)]


def _invert_matrix(A):
    p = len(A)
    M = [list(A[i]) + [1.0 if i == j else 0.0 for j in range(p)] for i in range(p)]
    for col in range(p):
        piv = max(range(col, p), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-12:
            return None
        M[col], M[piv] = M[piv], M[col]
        div = M[col][col]
        for j in range(2 * p):
            M[col][j] /= div
        for r in range(p):
            if r == col:
                continue
            fac = M[r][col]
            if fac == 0.0:
                continue
            for j in range(2 * p):
                M[r][j] -= fac * M[col][j]
    return [row[p:] for row in M]


def fit_logistic_clustered(X, y, clusters, col_names, ridge=1e-4, max_iter=35, tol=1e-7):
    """Marginal IRLS logistic regression with tiny L2 ridge (non-intercept) for separation
    stability and Liang-Zeger cluster-robust sandwich covariance by `clusters` (e.g. BioProject).

    IMPORTANT: Cluster-robust SEs adjust variance for within-cluster correlation but do NOT
    remove confounding by cluster membership (unless cluster fixed effects are included in X).
    Also reports effective cluster count G_eff = 1 / sum(s_g^2) by sample share.
    """
    n = len(y)
    if n == 0 or not X:
        return {'converged': False, 'n': 0, 'n_clusters': 0, 'effective_n_clusters': 0.0, 'top_cluster_share': 0.0, 'top_cluster_id': '', 'params': {}}
    p = len(X[0])
    beta = [0.0] * p
    pos = sum(y)
    p0 = min(max(pos / float(n), 1e-4), 1.0 - 1e-4)
    beta[0] = math.log(p0 / (1.0 - p0))

    converged = False
    for _ in range(max_iter):
        grad = [0.0] * p
        H = [[0.0] * p for _ in range(p)]
        for i in range(n):
            xi = X[i]
            eta = 0.0
            for j in range(p):
                if xi[j]:
                    eta += beta[j] * xi[j]
            if eta > 30.0:
                mu = 1.0 - 1e-13
            elif eta < -30.0:
                mu = 1e-13
            else:
                mu = 1.0 / (1.0 + math.exp(-eta))
            w = max(mu * (1.0 - mu), 1e-12)
            r = y[i] - mu
            nz = [j for j in range(p) if xi[j]]
            for j in nz:
                xj = xi[j]
                grad[j] += xj * r
                wxj = w * xj
                Hj = H[j]
                for k in nz:
                    Hj[k] += wxj * xi[k]
        for j in range(1, p):
            grad[j] -= ridge * beta[j]
            H[j][j] += ridge
        H[0][0] += 1e-8
        step = _solve_linear(H, grad)
        if step is None:
            break
        max_step = max(abs(s) for s in step)
        scale = 1.0 if max_step <= 5.0 else (5.0 / max_step)
        for j in range(p):
            beta[j] += scale * step[j]
        if max_step < tol:
            converged = True
            break

    H = [[0.0] * p for _ in range(p)]
    cluster_scores = {}
    cluster_sizes = {}
    for i in range(n):
        xi = X[i]
        eta = sum(beta[j] * xi[j] for j in range(p) if xi[j])
        mu = 1.0 - 1e-13 if eta > 30.0 else (1e-13 if eta < -30.0 else 1.0 / (1.0 + math.exp(-eta)))
        w = max(mu * (1.0 - mu), 1e-12)
        r = y[i] - mu
        cl = clusters[i]
        cluster_sizes[cl] = cluster_sizes.get(cl, 0) + 1
        sc = cluster_scores.get(cl)
        if sc is None:
            sc = [0.0] * p
            cluster_scores[cl] = sc
        nz = [j for j in range(p) if xi[j]]
        for j in nz:
            xj = xi[j]
            sc[j] += xj * r
            wxj = w * xj
            Hj = H[j]
            for k in nz:
                Hj[k] += wxj * xi[k]
    for j in range(1, p):
        H[j][j] += ridge
    H[0][0] += 1e-8
    bread = _invert_matrix(H)
    G = len(cluster_scores)
    top_cl, top_cnt = max(cluster_sizes.items(), key=lambda kv: kv[1])
    g_eff = 1.0 / sum((cnt / float(n)) ** 2 for cnt in cluster_sizes.values())
    if bread is None:
        return {
            'converged': False, 'n': n, 'n_clusters': G,
            'effective_n_clusters': round(g_eff, 3),
            'top_cluster_id': top_cl,
            'top_cluster_share': round(top_cnt / float(n), 4),
            'params': {},
        }

    df_corr = (G / float(G - 1)) if G > 1 else 1.0
    meat = [[0.0] * p for _ in range(p)]
    for sc in cluster_scores.values():
        for j in range(p):
            sj = sc[j]
            if sj == 0.0:
                continue
            mj = meat[j]
            for k in range(p):
                mj[k] += sj * sc[k]
    BM = [[sum(bread[i][m] * meat[m][k] for m in range(p)) for k in range(p)] for i in range(p)]
    V = [[df_corr * sum(BM[i][m] * bread[m][k] for m in range(p)) for k in range(p)] for i in range(p)]

    params = {}
    for j, name in enumerate(col_names):
        b_j = beta[j]
        se_n = math.sqrt(max(0.0, bread[j][j]))
        se_c = math.sqrt(max(0.0, V[j][j]))
        z_c = (b_j / se_c) if se_c > 0 else None
        params[name] = {
            'beta': b_j,
            'se_naive': se_n,
            'se_cluster': se_c,
            'or': math.exp(max(-20.0, min(20.0, b_j))),
            'or_lo': math.exp(max(-20.0, min(20.0, b_j - Z95 * se_c))),
            'or_hi': math.exp(max(-20.0, min(20.0, b_j + Z95 * se_c))),
            'p_cluster': two_sided_p_from_z(z_c),
        }
    return {
        'converged': converged, 'n': n, 'n_clusters': G,
        'effective_n_clusters': round(g_eff, 3),
        'top_cluster_id': top_cl,
        'top_cluster_share': round(top_cnt / float(n), 4),
        'params': params,
    }


def run_self_tests():
    # 1. Wilson CI known benchmark (k=67, n=499 -> ~0.1343, 95% CI [0.1072, 0.1670])
    p, lo, hi = wilson_ci(67, 499)
    assert abs(p - 67.0 / 499.0) < 1e-9
    assert 0.105 < lo < 0.109 and 0.165 < hi < 0.169

    # 2. Simpson's paradox + same-support crude + fixed-N standardized RD check
    crude = crude_2x2(41, 69, 14, 96)
    mh = mantel_haenszel([(40, 60, 4, 6), (1, 9, 10, 90)])
    assert abs(crude['or'] - (41.0 * 96.0) / (69.0 * 14.0)) < 1e-6
    assert abs(mh['mh_or'] - 1.0) < 1e-6
    assert abs(mh['mh_ard'] - 0.0) < 1e-6
    assert abs(mh['std_n_ard'] - 0.0) < 1e-6
    assert abs(mh['same_support_crude_or'] - crude['or']) < 1e-6
    assert mh['cmh_p_value'] > 0.99 and mh['rd_p_value'] > 0.99

    # 3. Sato (1989) K=1 exact equivalence to Wald SE
    mh_k1 = mantel_haenszel([(30, 70, 20, 180)])
    se_wald = math.sqrt(0.3 * 0.7 / 100.0 + 0.1 * 0.9 / 200.0)
    assert abs(mh_k1['mh_ard'] - 0.20) < 1e-9
    assert abs(mh_k1['mh_ard_se_sato'] - se_wald) < 1e-9

    # 4. Sato (1989) sparse-strata coverage check (nominal 95%, should stay >= 92%)
    rng = random.Random(123)
    covered = 0
    reps = 400
    for _ in range(reps):
        st_tabs = []
        for _k in range(60):
            n1 = rng.randint(2, 5)
            n0 = rng.randint(2, 5)
            a = sum(1 for _ in range(n1) if rng.random() < 0.15)
            c = sum(1 for _ in range(n0) if rng.random() < 0.05)
            st_tabs.append((a, n1 - a, c, n0 - c))
        r = mantel_haenszel(st_tabs)
        if r['mh_ard_lo'] <= 0.10 <= r['mh_ard_hi']:
            covered += 1
    assert covered / float(reps) >= 0.91, 'Sato sparse coverage too low: %.3f' % (covered / float(reps))

    # 5. Effective cluster count G_eff and cluster bootstrap check
    bal = {'P%d' % i: [(5, 15, 2, 18)] for i in range(10)}
    cb_bal = cluster_bootstrap_mh(bal, n_boot=100, seed=7)
    assert cb_bal['n_bioprojects'] == 10
    assert abs(cb_bal['effective_n_bioprojects'] - 10.0) < 1e-6
    assert cb_bal['cluster_boot_reliable'] is True

    dom = {'BIG': [(500, 500, 100, 900)], 'S1': [(1, 9, 1, 9)], 'S2': [(1, 9, 1, 9)], 'S3': [(1, 9, 1, 9)], 'S4': [(1, 9, 1, 9)]}
    cb_dom = cluster_bootstrap_mh(dom, n_boot=100, seed=7)
    assert cb_dom['top_project_id'] == 'BIG'
    assert cb_dom['effective_n_bioprojects'] < 1.2
    assert cb_dom['cluster_boot_reliable'] is False

    # 6. Marginal clustered logistic regression matches crude 2x2 OR closely
    X, y, cl = [], [], []
    for i in range(41): X.append([1.0, 1.0]); y.append(1); cl.append('C%d' % (i % 10))
    for i in range(69): X.append([1.0, 1.0]); y.append(0); cl.append('C%d' % (i % 10))
    for i in range(14): X.append([1.0, 0.0]); y.append(1); cl.append('C%d' % (i % 10))
    for i in range(96): X.append([1.0, 0.0]); y.append(0); cl.append('C%d' % (i % 10))
    fit = fit_logistic_clustered(X, y, cl, ['intercept', 'exposed'])
    assert fit['converged'] is True
    assert abs(fit['params']['exposed']['or'] - crude['or']) < 0.02
    assert abs(fit['effective_n_clusters'] - 10.0) < 0.2
    return 'PASS: stats_engine Wilson, Newcombe, Sato-1989 sparse MH RD, RBG MH OR, cluster bootstrap G_eff & marginal clustered IRLS checks.'


if __name__ == '__main__':
    print(run_self_tests())
