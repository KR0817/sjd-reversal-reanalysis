"""Reacquire the fixed public ITCM responses without accepting snapshot drift."""
from pathlib import Path
import argparse
import concurrent.futures
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import json
import threading
import time
import urllib.request

BASE=Path(__file__).resolve().parent
def digest(data):
    return hashlib.sha256(data).hexdigest()
def utc():
    return datetime.now(timezone.utc).isoformat()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--workers',type=int,choices=[1,2],default=2)
    parser.add_argument('--limit',type=int,default=461)
    args=parser.parse_args()
    if args.output.exists():
        raise ValueError('Output already exists; use a new directory')
    if not 1<=args.limit<=461:
        raise ValueError('Limit must be between1and461')
    source=BASE/'profiles.csv'
    rows=list(csv.DictReader(source.open(encoding='utf-8-sig')))
    assert len(rows)==461 and len({row['profile_id'] for row in rows})==461
    for row in rows:
        assert row['url']=='http://itcm.biotcm.net/getDEGs/'+str(int(row['profile_id']))
    rows=rows[:args.limit]
    args.output.mkdir(parents=True)
    (args.output/'responses').mkdir()
    lock=threading.Lock()
    next_start=[0.0]
    records=[]
    started=utc()
    def fetch(row):
        with lock:
            pause=max(0,next_start[0]-time.monotonic())
            if pause:time.sleep(pause)
            next_start[0]=time.monotonic()+0.5
        record={'profile_id':int(row['profile_id']),'url':row['url'],'started_utc':utc(),
                'expected_sha256_decoded':row['sha256_decoded'],'status':'FAILED'}
        try:
            request=urllib.request.Request(row['url'],headers={
                'User-Agent':'Academic reproducibility source check','Accept-Encoding':'identity'})
            with urllib.request.urlopen(request,timeout=40) as response:
                data=response.read(8000001)
                record.update(http_status=response.status,final_url=response.url,
                              content_type=response.headers.get('Content-Type'))
            if len(data)>8000000:raise ValueError('Response exceeds8MBbound')
            record.update(bytes_decoded=len(data),sha256_decoded=digest(data))
            name=f"responses/getDEGs_{row['profile_id']}.json.gz"
            stored=gzip.compress(data,mtime=0)
            (args.output/name).write_bytes(stored)
            record.update(file=name,bytes_stored=len(stored),sha256_stored=digest(stored))
            if record['sha256_decoded']!=row['sha256_decoded']:
                raise ValueError('Provider response differs from frozen decoded hash')
            values=json.loads(data)
            if not isinstance(values,list) or not values or not isinstance(values[0],dict):
                raise ValueError('Unexpected response schema')
            record.update(status='PASS_EXACT_RESPONSE',rows=len(values))
        except Exception as error:
            record['error']=str(error)
        record['ended_utc']=utc()
        return record
    pending_rows=iter(rows)
    failed=False
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        active={pool.submit(fetch,next(pending_rows)) for _ in range(min(args.workers,len(rows)))}
        while active:
            completed,active=concurrent.futures.wait(active,return_when=concurrent.futures.FIRST_COMPLETED)
            for future in completed:
                record=future.result()
                records.append(record)
                with (args.output/'records.jsonl').open('a',encoding='utf-8') as handle:
                    handle.write(json.dumps(record)+'\n')
                failed |= record['status']!='PASS_EXACT_RESPONSE'
                if len(records)%20==0 or failed:
                    print(json.dumps({'completed':len(records),'requested':len(rows),
                                      'latest_profile':record['profile_id'],'status':record['status']}),flush=True)
            if not failed:
                while len(active)<args.workers:
                    row=next(pending_rows,None)
                    if row is None:break
                    active.add(pool.submit(fetch,row))
    summary={'status':'PASS_FULL_LIBRARY' if len(records)==461 and not failed else
                     ('PASS_LIMITED_CHECK' if len(records)==len(rows) and not failed else 'STOPPED_FAILURE_OR_DRIFT'),
             'started_utc':started,'ended_utc':utc(),'manifest_sha256':digest(source.read_bytes()),
             'requested':len(rows),'retrieved':len(records),
             'exact_responses':sum(x['status']=='PASS_EXACT_RESPONSE' for x in records),
             'workers':args.workers,'minimum_request_start_interval_seconds':0.5,
             'archived_payload_fallback':False,'redistribution_permission_established':False}
    (args.output/'download_summary.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(summary,indent=2),flush=True)
    if failed:raise SystemExit(1)

if __name__=='__main__':main()
