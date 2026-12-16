"""Field comparison using X-ray peaks selected without reference to optical coordinates."""

"""Find X-ray peaks using event positions alone."""
import numpy as np
from scipy.spatial import cKDTree


def peaks(xy):
    tree = cKDTree(xy)
    n = tree.query_ball_point(xy, 2.0, return_length=True)
    out = []
    used = np.zeros(len(xy), bool)
    for i in np.argsort(-n):
        if n[i] < 10:
            break
        if used[i]:
            continue
        xy0 = xy[i]
        for j in range(6):
            m = tree.query_ball_point(xy0, 3.0)
            xy0 = xy[m].mean(0)
        if len(m) < 12:
            continue
        used[tree.query_ball_point(xy0, 10)] = True
        out.append([*xy0, len(m), n[i]])
    return np.array(out)
