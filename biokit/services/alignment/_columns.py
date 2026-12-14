"""Bounded column histograms shared by the alignment services."""

from collections.abc import Iterator

import numpy as np
from numpy.typing import NDArray

# A block of indices for bincount takes at most 2 MiB on a 64-bit
# system, except when a single column is larger than the cell budget.
_MAX_BLOCK_CELLS = 1 << 18
_MAX_BLOCK_COLUMNS = 16_384


def column_counts(
    rows: list[bytes], length: int, *, uppercase: bool = True
) -> Iterator[tuple[int, NDArray[np.intp], NDArray[np.intp]]]:
    """Yield the column offset, observed byte values, and counts by column."""
    if not rows or not length:
        return
    if any(len(row) < length for row in rows):
        raise IndexError("Requested columns exceed the length of an alignment row")

    # Bound both the input matrix and the histogram for very wide alignments.
    width = min(_MAX_BLOCK_COLUMNS, max(1, _MAX_BLOCK_CELLS // len(rows)))
    for start in range(0, length, width):
        stop = min(length, start + width)
        block = b"".join(row[start:stop] for row in rows)
        if uppercase:
            block = block.upper()

        symbols, counts = _count_block(block, stop - start)
        yield start, symbols, counts


def _count_block(block: bytes, width: int) -> tuple[NDArray[np.intp], NDArray[np.intp]]:
    # As in PhyKIT, give each column its own bins in a single bincount.
    # Compact the alphabet first so a four-symbol block needs four bins
    # per column instead of 256.
    symbols = np.flatnonzero(np.bincount(np.frombuffer(block, dtype=np.uint8)))
    table = bytearray(256)
    for index, symbol in enumerate(symbols):
        table[symbol] = index
    values = np.frombuffer(block.translate(table), dtype=np.uint8)
    offsets = np.arange(width, dtype=np.intp) * len(symbols)
    bins = values.reshape(-1, width) + offsets
    counts = np.bincount(bins.ravel(), minlength=width * len(symbols))
    return symbols, counts.reshape(width, len(symbols))
