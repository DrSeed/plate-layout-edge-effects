"""Plate layout, edge effects, and the normalisation that rescues them.

Wells on the outer ring of a microplate evaporate faster, sit at a different
temperature and get pipetted first. The resulting gradient is a property of the
plate, not of the samples — unless your layout happens to line the samples up
with it, in which case it becomes your result.
"""
import numpy as np

ROWS, COLS = 8, 12


def plate_artefact(edge=0.6, gradient=0.4, rows=ROWS, cols=COLS):
    """Systematic offset at every well: an outer-ring bump plus a smooth
    left-to-right gradient. Deterministic — the same plate every time."""
    r, c = np.meshgrid(np.arange(rows), np.arange(cols), indexing="ij")
    ring = ((r == 0) | (r == rows - 1) | (c == 0) | (c == cols - 1)).astype(float)
    # Distance from the plate's centre, scaled to [0, 1].
    dist = np.maximum(np.abs(r - (rows - 1) / 2) / ((rows - 1) / 2),
                      np.abs(c - (cols - 1) / 2) / ((cols - 1) / 2))
    return edge * (0.5 * ring + 0.5 * dist) + gradient * (c / (cols - 1))


def column_layout(rng, rows=ROWS, cols=COLS):
    """Treatment in the left half, control in the right. The most common
    layout there is, and perfectly confounded with a left-right gradient."""
    design = np.zeros((rows, cols), dtype=int)
    design[:, cols // 2:] = 1
    return design


def checkerboard_layout(rng, rows=ROWS, cols=COLS):
    """Alternate columns: balanced against any smooth gradient, and still easy
    to pipette."""
    design = np.zeros((rows, cols), dtype=int)
    design[:, 1::2] = 1
    return design


def random_layout(rng, rows=ROWS, cols=COLS):
    """Assign wells at random, keeping the two groups equal in size."""
    flat = np.zeros(rows * cols, dtype=int)
    flat[: rows * cols // 2] = 1
    rng.shuffle(flat)
    return flat.reshape(rows, cols)


def interior_only_mask(rows=ROWS, cols=COLS):
    """The practical fix everyone reaches for first: fill the outer ring with
    buffer and analyse the 60 interior wells."""
    mask = np.zeros((rows, cols), dtype=bool)
    mask[1:-1, 1:-1] = True
    return mask


def simulate_plate(rng, design, effect=0.0, noise=0.3, edge=0.6, gradient=0.4):
    """Measured value per well: treatment effect + plate artefact + noise."""
    artefact = plate_artefact(edge, gradient, *design.shape)
    return effect * design + artefact + rng.normal(0, noise, size=design.shape)


def median_polish(values, max_iter=20, tol=1e-6):
    """Tukey's median polish: strip a row median and a column median,
    repeatedly, until nothing moves. What is left is the residual — this is the
    core of the B-score used in high-throughput screening.
    """
    residual = np.array(values, dtype=float)
    overall = 0.0
    row_eff = np.zeros(residual.shape[0])
    col_eff = np.zeros(residual.shape[1])
    for _ in range(max_iter):
        rmed = np.median(residual, axis=1)
        residual -= rmed[:, None]
        row_eff += rmed
        delta = np.median(row_eff)
        row_eff -= delta
        overall += delta

        cmed = np.median(residual, axis=0)
        residual -= cmed[None, :]
        col_eff += cmed
        delta = np.median(col_eff)
        col_eff -= delta
        overall += delta
        if max(np.abs(rmed).max(), np.abs(cmed).max()) < tol:
            break
    return residual, dict(overall=overall, row=row_eff, col=col_eff)


def b_score(values):
    """Median-polish residual divided by its median absolute deviation."""
    residual, _ = median_polish(values)
    mad = np.median(np.abs(residual - np.median(residual)))
    return residual / (1.4826 * mad) if mad > 0 else residual
