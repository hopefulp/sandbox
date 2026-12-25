"""Numerical operations on coordinates, periodic images and translations."""


def number(s):
    """Read a real number, including Fortran D exponents."""
    return float(s.lower().replace("d", "e"))


def _cell_gaps(fractional):
    """Sorted fractional coordinates and gaps including the last-to-first gap."""
    import numpy as np

    frac = np.sort(fractional % 1.0, axis=0)
    wrapped = np.vstack((frac, frac[0] + 1.0))
    return frac, np.diff(wrapped, axis=0)


def molecule_images(fractional):
    """Integer shifts that put cell boundaries midway through the largest gaps."""
    import numpy as np

    frac, gaps = _cell_gaps(fractional)
    index = (gaps.argmax(axis=0), np.arange(3))
    boundary = frac[index] + gaps[index] / 2
    images = np.floor(fractional - boundary)
    return images[0] - images


def periodic_gaps(fractional, reciprocal):
    """Largest cyclic gaps along each plane normal (reciprocal basis without 2*pi)."""
    import numpy as np

    heights = 1.0 / np.linalg.norm(reciprocal, axis=1)
    _, gaps = _cell_gaps(fractional)
    return gaps.max(axis=0) * heights


def translation_rank(graph):
    """Maximum rank of lattice translations around cycles in a periodic graph.

    Each graph[i] contains (neighbor, integer image shift) pairs.
    """
    import numpy as np

    images = {}
    dimension = 0
    for root in range(len(graph)):
        if root in images:
            continue
        images[root] = np.zeros(3, dtype=int)
        pending = [root]
        translations = set()
        while pending:
            src = pending.pop()
            for dst, shift in graph[src]:
                image = images[src] + shift
                if dst not in images:
                    images[dst] = image
                    pending.append(dst)
                elif not np.array_equal(images[dst], image):
                    # A molecule straddling a boundary alone has no such cycle.
                    translations.add(tuple(image - images[dst]))
        if translations:
            dimension = max(dimension, int(np.linalg.matrix_rank(list(translations))))
    return dimension


def principal_axis(positions):
    """Unit vector of greatest positional variance, or None for a tied axis."""
    import numpy as np

    centered = positions - positions.mean(axis=0)
    values, vectors = np.linalg.eigh(centered.T @ centered)
    if np.isclose(values[-1], values[-2]):
        return None
    axis = vectors[:, -1]
    # Eigenvector signs are arbitrary. Show the dominant component as positive.
    return axis if axis[np.argmax(abs(axis))] > 0 else -axis
