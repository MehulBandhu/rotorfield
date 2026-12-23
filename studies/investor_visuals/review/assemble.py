"""Build a clean, local GitHub tree for review. Never writes to Git or the remote."""
from pathlib import Path
from tempfile import TemporaryDirectory
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent.relative_to(ROOT)
ASSETS = ('section.webp','section.png','fit.webp','fit.png','readings.png',
          'transect.png','paired.webp','paired.png','sites.png')
EVIDENCE = ('rf-section.csv','rf-readings.csv','rf-track.csv','rf-calibration.json',
            'rf-transect.csv','rf-drift-trials.csv','inertial-windows.csv','flight-tl-traces.csv')
CODE = ('section.py','measurements.py','science.py','surveys.py','trials.py')


def overlay(out):
    paths = [Path('docs/assets')/('rf-'+n) for n in ASSETS]
    paths.extend(Path('docs/evidence')/n for n in EVIDENCE)
    paths.extend(HERE/n for n in CODE)
    paths.append(Path('studies/check_results.py'))
    for path in paths:
        dest=out/path
        dest.parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(ROOT/path,dest)
    shutil.copyfile(ROOT/'README.review.md',out/'README.md')
    text=(ROOT/'docs/field-notes.md').read_text()
    (out/'docs/field-notes.md').write_text(text.replace('../README.review.md','../README.md'))
    for path,lead in [
        ('docs/README.md','[Flight data and simulation methods](field-notes.md) · [Check the published results](../studies/check_results.py)'),
        ('studies/README.md','Start with [check_results.py](check_results.py) to recompute the figures in the README. The [figure sources](investor_visuals/review/README.md) include the survey profile and the route comparison.'),
        ('docs/assets/README.md','The current README uses the original hardware photographs and [these data-derived figures](../../studies/investor_visuals/review/README.md). The earlier visual studies are preserved below.')]:
        path=out/path
        title,body=path.read_text().split('\n',1)
        path.write_text(title+'\n\n'+lead+'\n'+body)
    text=(ROOT/HERE/'README.md').read_text()
    text=text[text.index('## Rebuild the reader'):text.index('## Editorial review')]
    text=text.replace('## Rebuild the reader','## Rebuild the graphs').replace('python "$V/preview.py"\npython "$V/verify.py"','python3 studies/check_results.py')
    text=text.replace('For prose changes alone, run the last two. ','').replace('four reader commands','graph and results commands').replace(' and markdown-it-py','')
    (out/HERE/'README.md').write_text('# Figures and analysis\n\nThe [main results](../../../README.md) are backed by the [methods and data](../../../docs/field-notes.md).\n\n'+text.strip()+'\n')


def verify(out):
    paths=['README.md','docs/field-notes.md',str(HERE/'README.md')]
    for path in paths:
        source=out/path
        text=source.read_text()
        if 'README.review.md' in text:
            raise ValueError(f'Private review path in {path}')
        links=re.findall(r'\]\(([^)]+)\)|(?:src|srcset)="([^"]+)"',text)
        for item in links:
            ref=item[0] or item[1]
            if ref.startswith('https://'):
                continue
            name,_,anchor=ref.partition('#')
            p=source.parent/name if name else source
            if not p.is_file() or out not in p.resolve().parents:
                raise ValueError(ref)
            if anchor:
                heads=re.findall('^#+ (.*)$',p.read_text(),re.M)
                if anchor not in [re.sub('[^a-z0-9 -]','',h.lower()).replace(' ','-') for h in heads]:
                    raise ValueError(ref)
    subprocess.run([sys.executable,'-I','-S','studies/check_results.py'],cwd=out,check=True)
    print('Verified links and results from the clean draft tree.')


def assemble(target):
    if target.exists():
        raise FileExistsError('Choose a new directory for the draft')
    target.parent.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=target.parent) as temp:
        work=Path(temp)
        archive=work/'base.tar'
        subprocess.run(['git','archive','--format=tar','-o',str(archive),'HEAD'],cwd=ROOT,check=True)
        folder=work/'tree'
        folder.mkdir()
        subprocess.run(['tar','-xf',str(archive),'-C',str(folder)],check=True)
        if any(path.is_symlink() for path in folder.rglob('*')):
            raise ValueError('Unexpected symlink in archive')
        overlay(folder)
        verify(folder)
        folder.rename(target)


if __name__=='__main__':
    assemble(Path(sys.argv[1]).resolve())
