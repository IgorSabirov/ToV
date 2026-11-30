"""Read numeric samples from Fig. 16a in the authors' arXiv v2 source (requires Pillow)."""
import argparse
import hashlib
import io
import json
from itertools import groupby
from pathlib import Path
import tarfile

from PIL import Image


def digest(data):
    return hashlib.sha256(data).hexdigest()


def inspect(path):
    with tarfile.open(path) as archive:
        name = 'script_figure_these/sqrtSHD/growing_axis.pdf'
        figure = archive.extractfile(name).read()
        tex = archive.extractfile('njp.tex').read().decode()
        names = archive.getnames()
    if digest(figure) != '4ab37dde967cc4f30a2dd1fe523e88325c5fd26c1b4cf601d6d0fc23cfeefc70':
        raise ValueError('Unexpected Fig. 16a source')
    if '{'+name+'}' not in tex:
        raise ValueError('Figure is not included by njp.tex')
    first = figure.index(b'\xff\xd8\xff')
    last = figure.index(b'\xff\xd9', first)+2
    jpeg = figure[first:last]
    with Image.open(io.BytesIO(jpeg)) as im:
        im.load()
        assert im.size == (1280,1280)
        columns = (80,90,95,100,105,110,120,820,830,835,840,845,850,860)
        pixels = {str(x):list(im.getpixel((x,30))) for x in columns}
    return dict(archive_sha256=digest(Path(path).read_bytes()),archive_members=len(names),
                member=name,figure_sha256=digest(figure),jpeg_sha256=digest(jpeg),
                image_size=[1280,1280],row=30,RGB=pixels)


def thesis_panel(path, include_rows=False):
    import fitz  # PyMuPDF, needed only for the independent lossless plate
    if digest(Path(path).read_bytes()) != 'e908d167a74f77bb05ca39904d07c2fe35bc9171525972dcefdeaa04f5ba20b8':
        raise ValueError('Unexpected thesis file')
    with fitz.open(path) as document:
        page = document[96]
        refs = [row[0] for row in page.get_images() if row[2:4] == (1280,1280)]
        ref, = refs
        mask = next(row[1] for row in page.get_images() if row[0] == ref)
        opaque = set(fitz.Pixmap(document,mask).samples) == {255}
        pm = fitz.Pixmap(document,ref)
        image = Image.frombytes('RGB',(1280,1280),pm.samples)
    def boundaries(y):
        return {x for x in range(1280) if image.getpixel((x,y)) == (0,0,0)}
    uniform = set(range(10,1280,20))
    assert boundaries(10) == set(range(0,1280,20))
    assert boundaries(30)-uniform == {100,840} and uniform-boundaries(30) == {10}
    result = dict(opaque=opaque, rgb_sha256=digest(pm.samples),added_vs_midpoints=[100,840],absent_vs_midpoints=[10],
                local_rgb={str(x):list(image.getpixel((x,30))) for x in (820,830,835,840,845,850,860)})

    if include_rows:
        result['scanlines'] = {
            str(y): [[len(list(run)), bytes(rgb).hex()] for rgb, run in
                     groupby(image.getpixel((x, y)) for x in range(image.width))]
            for y in (10, 30)}
    return result


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('archive',type=Path)
    parser.add_argument('--thesis', type=Path)
    args = parser.parse_args()
    result = inspect(args.archive)
    if args.thesis:
        result['thesis_figure_4_23'] = thesis_panel(args.thesis)
    print(json.dumps(result,indent=2))
