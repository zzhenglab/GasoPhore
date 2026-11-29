"""Acquisition policies used in the published working-capacity evaluation."""
from math import dist, erf, exp, isfinite, pi, sqrt
from statistics import mean, pstdev

def expected_improvement(features, observed, length):
    """Return EI for unpurchased hosts from visible features and acquired (swing, SE) pairs."""
    if length <= 0 or not observed or not set(observed) <= features.keys():
        raise ValueError("Expected a positive kernel length and acquired hosts within the candidate set")
    hosts = sorted(features)
    mu = mean(y for y, _ in observed.values())
    scale = max(pstdev(y for y, _ in observed.values()), 0.05 * abs(mu), 1e-6)
    means = [0.0] * len(hosts)
    cov = [[exp(-0.5 * (dist(features[a], features[b]) / length) ** 2) for b in hosts] for a in hosts]
    for host in sorted(observed):
        pos = hosts.index(host)
        value, error = observed[host]
        if not isfinite(value) or not isfinite(error) or error < 0:
            raise ValueError("Acquired estimates must have finite means and nonnegative standard errors")
        col = [row[pos] for row in cov]
        pivot = cov[pos][pos] + (error / scale) ** 2 + 1e-10
        delta = ((value - mu) / scale - means[pos]) / pivot
        means = [m + c * delta for m, c in zip(means, col)]
        cov = [[v - col[i] * col[j] / pivot for j, v in enumerate(row)] for i, row in enumerate(cov)]
    incumbent = max(y for y, _ in observed.values())
    scores = {}
    for i, h in enumerate(hosts):
        if h in observed:
            continue
        gain = mu + scale * means[i] - incumbent
        sigma = scale * sqrt(max(cov[i][i], 0.0))
        if sigma == 0:
            scores[h] = max(gain, 0.0)
        else:
            z = gain / sigma
            scores[h] = max(0.0, gain * (1 + erf(z / sqrt(2))) / 2 + sigma * exp(-z*z/2) / sqrt(2*pi))
    return scores


def next_host(method, features, observed, length):
    available = sorted(features.keys() - observed.keys())
    if method == "expected_improvement":
        scores = expected_improvement(features, observed, length)
    elif method == "single_point":
        scores = {h:features[h][0] for h in available}
    elif method == "diversity":
        scores = {h:min(dist(features[h], features[q]) for q in observed) for h in available}
    else:
        raise ValueError(f"Unknown acquisition method {method}")
    return max(available, key=scores.__getitem__)


def normalize(raw):
    columns = list(zip(*raw.values()))
    if not all(isfinite(x) for col in columns for x in col):
        raise ValueError("Nonfinite public feature")
    ranges = [(min(c), max(c) - min(c)) for c in columns]
    return {host: tuple((x - low) / span if span else 0.0 for x, (low, span) in zip(row, ranges))
            for host, row in raw.items()}
