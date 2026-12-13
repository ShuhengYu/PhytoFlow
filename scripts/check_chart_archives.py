"""Render all demos and execute each exported ZIP from an unrelated working directory."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile
from PIL import Image

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from phytoflow.charts.engine import BioChartManager, CHART_SPECS


def pixels(p):
    with Image.open(p) as img:
        return img.size, hashlib.sha256(img.convert('RGBA').tobytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('python',type=Path,help="Another environment with only requirements.txt and its dependencies")
    ap.add_argument('receipt',type=Path)
    args = ap.parse_args()
    if not __debug__:
        raise SystemExit('Enable assertions')
    # Resolving the executable symlink bypasses pyvenv.cfg on Unix. Preserve
    # the requested environment when the child starts in an unrelated folder.
    python = str(args.python.expanduser().absolute())
    with TemporaryDirectory() as temp:
        root = Path(temp)
        subprocess.run([python,'-I','-c','import importlib.util as u; assert not u.find_spec("phytoflow")'],cwd=temp,check=True)
        manager = BioChartManager(root/'original')
        checks={}
        for spec in CHART_SPECS:
            name = spec.id
            data = manager.load_demo(name)
            output = manager.render_chart(chart_id=name,dataset_id=data['dataset_id'],
                                          mapping=data['suggested_mapping'],options={'dpi':120})
            d = root/'重绘 example'/name
            with ZipFile(manager.resolve_render_file(output['render_id'],'zip')) as z:
                assert z.testzip() is None
                z.extractall(d)
            subprocess.run([python,'-I',str(d/'reproduce_chart.py')], cwd=root, stdout=subprocess.DEVNULL,
                           timeout=150,check=True)
            dest=d/'reproduced'
            for ext,header in [('pdf',b'%PDF-'),('png',b'\x89PNG'),('svg',b'<svg')]:
                assert header in (dest/f'{name}.{ext}').read_bytes()[:600]
            for f in ['input_data.tsv','recipe.json']:
                assert (dest/f).read_text(encoding='utf8')==(d/f).read_text(encoding='utf8'), (name,f)
            table_hash = None
            if spec.category == 'studio' or name=='volcano_plot':
                tsv = name + '_plot_data.tsv'
                assert (dest/tsv).read_bytes() == (d/tsv).read_bytes()
                table_hash = hashlib.sha256((dest/tsv).read_bytes()).hexdigest()
                assert table_hash == json.loads((d/'recipe.json').read_text(encoding='utf8'))['plot_data_sha256']
            size,sha=pixels(d/f'{name}.png')
            same = (size,sha)==pixels(dest/f'{name}.png')
            checks[name]=dict(same_pixels=same,dimensions=size,pixel_sha256=sha)
            if table_hash:
                checks[name]['plot_data_sha256'] = table_hash
            print(name,same,flush=True)
            args.receipt.parent.mkdir(exist_ok=True,parents=True)
            args.receipt.write_text(json.dumps({'packages':(d/'requirements.txt').read_text().splitlines(),
                                                'checks':checks},indent=2)+'\n',encoding='utf8')
        assert len(checks)==len(CHART_SPECS) and all(t['same_pixels'] for t in checks.values())


if __name__=='__main__':
    main()
