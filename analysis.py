"""Descriptive statistics, written by hand (no statistics/numpy library).

The database only filters and returns raw rows; every number shown by `group` and `stats` is computed here.
"""


def group_by(rows, column):
    """Split rows into groups by the value in one column. Returns {value: [rows with that value]}."""
    groups = {}
    for row in rows:
        key = row[column]
        if key not in groups:
            groups[key] = []
        groups[key].append(row)
    return groups


def frequencies(values):
    """Count how many times each value occurs. Returns {value: count}."""
    counts = {}
    for value in values:
        if value not in counts:
            counts[value] = 0
        counts[value] += 1
    return counts


def mean(values):
    """Arithmetic mean: sum / n."""
    total = 0
    for value in values:
        total += value
    return total / len(values)


def median(values):
    """Middle value of the sorted list; for an even count, the average of the two middle values."""
    ordered = sorted(values)
    n = len(ordered)
    middle = n // 2
    if n % 2 == 1:
        return float(ordered[middle])  # float, so the median always prints the same way
    return (ordered[middle - 1] + ordered[middle]) / 2


def std_dev(values):
    """Sample standard deviation: sqrt( sum((x - mean)^2) / (n - 1) ). 0 for a single value."""
    if len(values) < 2:
        return 0.0
    m = mean(values)
    squares = 0.0
    for value in values:
        squares += (value - m) ** 2
    return (squares / (len(values) - 1)) ** 0.5


def describe(values):
    """Summary of a list of numbers: count, min, max, mean, median and standard deviation."""
    return {
        "n": len(values),
        "min": min(values),
        "max": max(values),
        "mean": mean(values),
        "median": median(values),
        "std": std_dev(values),
    }


def bar(value, max_value):
    """Text bar for the console: the biggest value gets 30 blocks, the others proportionally fewer."""
    blocks = round(30 * value / max_value)
    return "█" * blocks
