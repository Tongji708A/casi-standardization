"""Generic hash-locked supplementary-analysis runner support."""
import argparse,hashlib,json,pathlib,platform,os

def setup():
 p=argparse.ArgumentParser();p.add_argument('--input-root',type=pathlib.Path,required=True);p.add_argument('--manifest',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--smoke',action='store_true');a=p.parse_args();a.input_root=a.input_root.resolve();manifest=json.loads(a.manifest.read_text(encoding='utf-8-sig'))
 for rel,h in manifest['files'].items():
  f=(a.input_root/rel).resolve();assert a.input_root in f.parents,'path outside input root';assert hashlib.sha256(f.read_bytes()).hexdigest()==h,rel
 a.provenance={'code_sha256':{q.name:hashlib.sha256(q.read_bytes()).hexdigest() for q in pathlib.Path(__file__).resolve().parent.glob('*.py')},'manifest_sha256':hashlib.sha256(a.manifest.read_bytes()).hexdigest(),'input_sha256':manifest['files'],'machine':os.environ.get('RCQ_MACHINE',platform.node()),'job':os.environ.get('RCQ_JOB'),'scientific_pass':None,'mode':'smoke' if a.smoke else 'formal'};a.out.mkdir(parents=True,exist_ok=False);return a

def output(a,d,report):
 d.update(a.provenance);(a.out/'summary.json').write_text(json.dumps(d,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf8');(a.out/'report.md').write_text(report,encoding='utf8');print(json.dumps({'completed':True,'scientific_pass':None,'mode':d['mode']}))
