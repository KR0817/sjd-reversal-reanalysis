"""Reconstruct fixed ordered effects only from freshly reacquired hash-matched responses."""
from pathlib import Path
import argparse
import csv
import gzip
import hashlib
import json
import numpy as np
import pandas as pd

BASE=Path(__file__).resolve().parent
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--downloads',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.output.exists():raise ValueError('Output already exists')
    summary=json.loads((args.downloads/'download_summary.json').read_text())
    if summary['status']!='PASS_FULL_LIBRARY':raise ValueError('Full matching acquisition required')
    profiles=list(csv.DictReader((BASE/'profiles.csv').open(encoding='utf-8-sig')))
    lock=json.loads((BASE/'historical_gene_lock.json').read_text())
    genes=lock['gene_list']
    order=[str(x) for x in sorted(int(x) for x in lock['ids'])]+['100','316','137']
    assert len(order)==len(set(order))==461 and len(genes)==len(set(genes))==11714
    sources={row['profile_id']:row for row in profiles}
    effects={}
    checks=[]
    for pid in order:
        raw=gzip.decompress((args.downloads/'responses'/f'getDEGs_{pid}.json.gz').read_bytes())
        digest=hashlib.sha256(raw).hexdigest()
        if digest!=sources[pid]['sha256_decoded']:raise ValueError('Changed response for profile'+pid)
        frame=pd.DataFrame(json.loads(raw))
        columns=[col for col in frame if col.endswith('_log2FC')]
        if len(columns)!=1:raise ValueError('Ambiguous effect column for profile'+pid)
        keep=frame.genesymbol.notna() & ~frame.genesymbol.duplicated(keep=False)
        values=pd.to_numeric(frame.loc[keep].set_index('genesymbol')[columns[0]],errors='coerce').reindex(genes)
        if not np.isfinite(values.to_numpy()).all():raise ValueError('Nonfinite locked-domain effect for profile'+pid)
        effects[pid]=values
        checks.append({'profile_id':pid,'response_sha256':digest,'selected_genes':len(values),
                       'effect_column':columns[0],'response_rows':len(frame)})
    matrix=pd.DataFrame(effects,index=genes)
    matrix.index.name='gene'
    assert matrix.shape==(11714,461) and list(matrix.columns)==order
    recipe=json.loads((BASE/'serialization_recipe.json').read_text())
    decoded=matrix.to_csv(lineterminator='\r\n').encode('utf-8')
    if hashlib.sha256(decoded).hexdigest()!=recipe['decoded_csv_sha256']:
        raise ValueError('Reconstructed CSV differs from fixed serialization digest')
    args.output.mkdir(parents=True)
    # The preserved timestamp is a compression header field, not a retrieval date.
    matrix.to_csv(args.output/'drug_effects.csv.gz',lineterminator='\r\n',
                  compression={'method':'gzip','mtime':recipe['gzip_mtime'],
                               'compresslevel':recipe['gzip_compression_level']})
    actual_sha=hashlib.sha256((args.output/'drug_effects.csv.gz').read_bytes()).hexdigest()
    if actual_sha!=recipe['gzip_sha256']:
        raise ValueError('CSV matched but gzip bytes differ; do not update the frozen package manifest')
    result={'status':'RECONSTRUCTED_PENDING_REFERENCE_COMPARISON','shape':list(matrix.shape),
            'finite_effects':int(np.isfinite(matrix.to_numpy()).sum()),'profile_order':order,
            'gene_order_sha256':hashlib.sha256('\n'.join(genes).encode()).hexdigest(),
            'drug_matrix_sha256':actual_sha,'decoded_csv_sha256':hashlib.sha256(decoded).hexdigest(),
            'serialization_recipe_replayed':True,
            'gzip_header_time_is_historical_serialization_metadata_not_new_retrieval_time':True,
            'numpy':np.__version__,'pandas':pd.__version__,'checks':checks,
            'source':'Newly retrieved public ITCM responses; frozen ordered gene and profile selection',
            'old_matrix_read_during_reconstruction':False}
    (args.output/'reconstruction.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k not in ['checks','profile_order']},indent=2))

if __name__=='__main__':main()
