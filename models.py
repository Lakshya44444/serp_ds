"""Small wrapper classes shared by train.py and predict_map.py (needed for loading saved models)."""
import numpy as np


class ClippedModel:
    """Wraps a regressor so predictions stay in the physical range 0-100 %."""

    def __init__(self, model):
        self.model = model

    def fit(self, X, y):
        self.model.fit(X, y)
        return self

    def predict(self, X):
        return np.clip(self.model.predict(X), 0, 100)


class PaperDensityEq:
    """Mathur & Mukerji (2025) Table 3: rho = -0.007 s + 3.24  ->  s = (3.24 - rho)/0.007.
    No fitting: it is the published baseline. Uses only the first column (rho)."""

    def fit(self, X, y):
        return self

    def predict(self, X):
        return np.clip((3.24 - np.asarray(X)[:, 0]) / 0.007, 0, 100)
