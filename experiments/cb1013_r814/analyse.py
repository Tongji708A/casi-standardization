from selftests import selftest
from common import setup,output
from core import run_variant
import json,hashlib

def main():
 a=setup();checks=selftest(a.input_root);cfg=json.loads((a.input_root/'config.json').read_text());included=run_variant(a.input_root,smoke=a.smoke);excluded=run_variant(a.input_root,drop=cfg['targetID'],smoke=a.smoke)
 d={'included':included,'excluded':excluded,'scientific_pass':None,'analysis_sha256':hashlib.sha256(open(__file__,'rb').read()).hexdigest(),'source_machine':cfg['source_machine'],'source_job':cfg['source_job'],'source_attempt':cfg['source_attempt']}
 report='# Frozen single-item sensitivity\n\nIncluded H2 separation pairs: '+str(included['M2']['H2_separation_pairs'])+'\n\nExcluded H2 separation pairs: '+str(excluded['M2']['H2_separation_pairs'])+'\n\nBoth variants use frozen grouping and original estimator. DGroup PCA is refitted within the same class. Original H1/M3/M4 and thresholds are unchanged. Bootstrap intervals are descriptive, not causal. Smoke results are not formal evidence.'
 d['step_regression_checks']=checks
 output(a,d,report)
if __name__=='__main__':main()
