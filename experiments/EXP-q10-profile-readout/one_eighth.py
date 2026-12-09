"""Retrospective replay of the archived i/q=1/8 calibration in both windows."""
import json

from calibration import ARCHIVE
from forecast import SHAPES, calibrated
from instrument import SETTINGS, synthetic_receipts


if __name__ == '__main__':
    optics = json.loads(ARCHIVE.read_text())['optical']
    near = optics['d2_iq0.125'][1]['first_pulse']
    far = optics['d3_iq0.125'][1]
    areas = [near['on']['area'], far['first_pulse']['on']['area'], far['first_pulse']['off']['area']]
    case = 'archived_one_eighth'
    SETTINGS[case] = (1/8, 1.)
    rows = {}
    max_error = 0.
    for shape in SHAPES:
        prediction = calibrated(areas, shape)
        receipts = synthetic_receipts(case, shape)
        for window, obs in receipts.items():
            marks = prediction['windows'][window]['stamps']
            max_error = max(max_error, *(abs(m-r) for m,r in zip(marks, obs, strict=True)))
            if shape == 'full':
                archived = far['receiver'][window]['proper_stamps']
                max_error = max(max_error, *(abs(m-r) for m,r in zip(marks, archived, strict=True)))
        rows[shape] = dict(prediction=prediction, independent_synthetic_stamps=receipts)
    assert max_error < 1e-9
    print(json.dumps(dict(kind='retrospective_model_replay', calibration_areas=areas,
                          profiles=rows, max_stamp_difference=max_error), indent=2))
