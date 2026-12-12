import copy
import json

import numpy as np

from second_hazard import run


def committed():
    return json.loads((run.OUT / "results.json").read_text())


def test_readme_numbers_come_from_the_results_file():
    assert (run.ROOT / "README.md").read_text() == run.readme(committed())


def test_comparison_used_by_make_check_notices_a_changed_number():
    a = committed()
    b = copy.deepcopy(a)
    assert run.differences(a, b) == []
    b["sweep"]["all"]["of_those_missed"] *= 1.01
    assert len(run.differences(a, b)) == 1


def test_right_model_never_loses_on_any_map():
    s = run.Setting()
    grids, _ = run.maps(s)
    for _, _, gain in grids.values():
        assert gain.min() >= -1e-12 and (gain > 1e-3).any() and (abs(gain) < 1e-12).any()


def test_season_with_no_clock_equals_the_textbook_cost_loss_answer():
    """Instant product and protection: ordering at once is best, so the one-shot formula is exact."""
    s = run.Setting()
    ratio = np.linspace(0.05, 0.9, 40)
    a, b = s.price(ratio, lead=0, earliest=0, daily=1.0)
    saved = run.BASE["effect"]
    one_shot = run.single_decision_value(ratio * saved, saved, s.classes())
    assert one_shot.max() > 0.01
    assert np.abs((a - b) - one_shot).max() < 1e-12
