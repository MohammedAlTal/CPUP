import pandas as pd


def target_rank_correlation(left: pd.Series, right: pd.Series) -> float:
    """Compute Pearson correlation of average ranks over observed pairs and flag undefined comparisons."""
    pairs = pd.concat([left, right], axis=1).dropna()
    if len(pairs) < 2 or pairs.nunique().min() < 2:
        return float("nan")
    ranks = pairs.rank(method="average")
    return float(ranks.iloc[:, 0].corr(ranks.iloc[:, 1]))
