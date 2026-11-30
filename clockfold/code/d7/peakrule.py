"""MASKED_CANDIDATE_PREREG Amendment 3 (peak-frequency rule), shared decision function.
r = n (p^(-1/n) - 1) from the test's p and its decoy count n; sigma = 0.276 / sqrt(r) resolution elements (Cramer-Rao
bound for the frequency of a sinusoid in white noise, 1/span units); the fine-scan power peak d_hat (offset from the true
harmonic, resolution elements). PEAK CANDIDATE iff |d_hat| <= 3 sigma AND |d_hat - d_L| >= 4 sigma for every masking line."""
import math
def verdict(p, n, d_hat, d_lines):
    r = n * (p ** (-1.0 / n) - 1.0) if p > 0 else float("inf"); sig = 0.276 / math.sqrt(r)
    near = abs(d_hat) <= 3 * sig; far = all(abs(d_hat - dl) >= 4 * sig for dl in d_lines)
    return r, sig, near and far, f"r {r:.0f}, sigma {sig:.4f} res; |d_hat| {abs(d_hat):.4f} {'<=' if near else '>'} 3sigma; nearest line {min([abs(d_hat - dl) for dl in d_lines] or [float('inf')]):.4f} res {'>=' if far else '<'} 4sigma"
