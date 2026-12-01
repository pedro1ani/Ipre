"""Controles para futuros ensayos pareados. No completan la matriz publicada."""
from sklearn.experimental import enable_iterative_imputer  # noqa: F401
from sklearn.impute import IterativeImputer, KNNImputer, SimpleImputer
from sklearn.linear_model import BayesianRidge


def referencias():
    return {
        "mediana": SimpleImputer(strategy="median"),
        "knn": KNNImputer(n_neighbors=3),
        "iterativo": IterativeImputer(estimator=BayesianRidge(), initial_strategy="median",
                                     max_iter=10, random_state=42, sample_posterior=False),
    }
