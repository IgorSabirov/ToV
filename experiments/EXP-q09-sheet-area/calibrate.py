"""Read only the two calibration preparations and write the two predictions."""
import json
from fractions import Fraction as F

from mesh import IMPULSE, RIM, kick_and_drift, neutral_links, polygon, read_rim

EMPTY = ((0,2), (1,2))
SINGLE = ((0,0), (2,2))


def predict(empty, single):
    base, one = read_rim(empty), read_rim(single)
    # Reflection x -> 2-x supplies the right-hand displacement from the one calibration.
    predicted_vertices = []
    for x, y in RIM:
        mirror = (2-x,y)
        dx = single[x,y][0]-empty[x,y][0]
        dy = single[x,y][1]-empty[x,y][1]
        right_dx = -(single[mirror][0]-empty[mirror][0])
        right_dy = single[mirror][1]-empty[mirror][1]
        predicted_vertices.append((empty[x,y][0]+dx+right_dx,empty[x,y][1]+dy+right_dy))
    delta = one-base
    return dict(impulse=str(IMPULSE), read_time=1, calibration_empty=EMPTY, calibration_single=SINGLE,
                base_area=str(base), one_area=str(one), delta=str(delta), scalar_double=str(base+2*delta),
                scalar_variance_contrast=str(delta**2 / 9),
                vertex_double=str(polygon(predicted_vertices)),
                vertex_double_rim=[[str(v) for v in point] for point in predicted_vertices])


def forecast():
    empty = kick_and_drift(neutral_links(*EMPTY))
    single = kick_and_drift(neutral_links(*SINGLE))
    # Control changes exactly one inverse mass. Obtain its single prediction
    # from the same primary calibration without another measured area.
    adjusted = single.copy()
    x, y = (1, 1)
    px, py = single[x,y]
    adjusted[x,y] = (x + (px-x)/2, py)
    return {'uniform': predict(empty, single), 'anisotropic': predict(empty, adjusted)}


if __name__ == '__main__':
    print(json.dumps(forecast(), ensure_ascii=False, indent=2))
