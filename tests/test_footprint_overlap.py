import numpy as np

from multan_thermal.worldcover import LABELS
from scripts.footprint_overlap import overlap_counts


def test_only_common_cells_contribute_to_shared_block_and_class_counts():
    # In block zero both dates have vegetation, but they occupy different parent cells.
    masks = {'first': np.array([[True, False, True]]), 'second': np.array([[False, True, True]])}
    labels = np.full((3, 9), LABELS.index('vegetation'))
    labels[:, 6:] = LABELS.index('water')
    counts = {(date, group): (cells, blocks)
              for date, group, cells, blocks in overlap_counts(masks, labels, block_parents=2)}
    assert counts['first', 'all'] == counts['second', 'all'] == (18, 2)
    assert counts['shared', 'all'] == counts['shared', 'water'] == (9, 1)
    assert counts['shared', 'vegetation'] == (0, 0)
    assert ('any_date', 'all') not in counts

    union = {group: (cells, blocks) for date, group, cells, blocks in
             overlap_counts(masks, labels, block_parents=2, include_union=True) if date == 'any_date'}
    assert union['all'] == (27, 2)
    assert union['water'] == (9, 1)
    assert union['vegetation'] == (18, 1)
