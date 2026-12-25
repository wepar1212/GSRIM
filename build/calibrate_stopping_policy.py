"""Calibrate a hash-bound direct-table/BV policy and nested publication tests.

The default training hash is the frozen 0.3 legacy CSV. Exposed development
and new reserve benchmark points must never be passed as calibration input.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gsrim.iaea_stopping import load_index
from gsrim.stopping_policy import build_policy,source_hashes

FROZEN_TRAINING_SHA256='9a4dbcb9374d68b4045ff28ed569e754dbe258c7fcb5c23a041aabe27fb2feed'


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv',type=Path)
    parser.add_argument('--expected-training-sha256',default=FROZEN_TRAINING_SHA256)
    parser.add_argument('--policy-output',type=Path,required=True)
    parser.add_argument('--report-output',type=Path,required=True)
    parser.add_argument('--projectile',action='append')
    parser.add_argument('--target',action='append')
    parser.add_argument('--max-materials',type=int)
    args=parser.parse_args()
    if args.max_materials is not None and args.max_materials<1:
        raise ValueError('max-materials must be positive')
    hashes=source_hashes();index=load_index(args.csv)
    if index.source_sha256!=args.expected_training_sha256:
        raise ValueError('Training CSV differs from explicitly frozen input hash')
    start=time.perf_counter()
    policy,report=build_policy(index,projectiles=args.projectile,targets=args.target,max_materials=args.max_materials)
    if source_hashes()!=hashes:
        raise RuntimeError('Policy implementation changed during calibration; rerun after source freeze')
    if hashlib.sha256(Path(index.source_path).read_bytes()).hexdigest()!=index.source_sha256:
        raise RuntimeError('Training data changed during calibration')
    policy['source_files_sha256']=hashes
    policy['training_scope']={'projectiles':args.projectile,'targets':args.target,'max_materials':args.max_materials}
    report['source_files_sha256']=hashes;report['elapsed_s']=time.perf_counter()-start
    args.policy_output.parent.mkdir(parents=True,exist_ok=True);args.report_output.parent.mkdir(parents=True,exist_ok=True)
    args.policy_output.write_text(json.dumps(policy,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    report['policy_file_sha256']=hashlib.sha256(args.policy_output.read_bytes()).hexdigest()
    args.report_output.write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps({'policy':str(args.policy_output),'policy_sha256':report['policy_file_sha256'],
                      'materials':report['materials'],'outer_folds':len(report['outer_folds']),
                      'summary':report['summary'],'decisions':report['policy_decision_counts'],
                      'elapsed_s':report['elapsed_s']},ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
