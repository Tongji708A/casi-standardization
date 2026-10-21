import tempfile,pathlib,shutil,json
from core import run_variant

def selftest(root):
 try:run_variant(root,drop='DB_No999O10K7',smoke=True)
 except AssertionError as e:assert 'only the configured targetID may be dropped' in str(e)
 else:raise AssertionError('non-target drop accepted')
 with tempfile.TemporaryDirectory() as t:
  p=pathlib.Path(t)/'inputs';shutil.copytree(root,p);groups=json.loads((p/'groups.json').read_text());r=json.loads((p/'profiles.json').read_text());r.pop(next(iter(groups.values()))[0]);(p/'profiles.json').write_text(json.dumps(r))
  try:run_variant(p,smoke=True)
  except AssertionError as e:assert 'profiles.json and groups.json disagree' in str(e)
  else:raise AssertionError('missing grouped profile accepted')
 return ['reject non-target exclusion','reject missing grouped profile']
