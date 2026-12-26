"""Optional retrieval into a separate directory for an explicit new vintage."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
import csv
import hashlib
import json
import subprocess
import sys
import time
import numpy as np
import pandas as pd

ASSETS = ['PAVE','KO','BTC-USD','PPLT','GLD','SLV','EWZ','ETH-USD','INDA']
HERE = Path(__file__).resolve().parent

def fetch(asset):
    path = raw / (asset + '.json')
    for trial in range(3):
        host = 1 + trial % 2
        url = (f'https://query{host}.finance.yahoo.com/v8/finance/chart/{asset}'
               '?period1=1546300800&period2=1767225600&interval=1d')
        try:
            payload = subprocess.check_output(
                ['curl','-fsSL','--max-time','40','-A','Mozilla/5.0',url])
            when = datetime.now(timezone.utc).isoformat()
            rec = json.loads(payload)['chart']['result'][0]
            assert rec['meta']['symbol'] == asset and rec['meta']['currency'] == 'USD'
            dates = pd.to_datetime(rec['timestamp'], unit='s', utc=True).strftime('%Y-%m-%d')
            data = pd.DataFrame(dict(Date=dates, Asset=asset,
                                     Adjusted=rec['indicators']['adjclose'][0]['adjclose']))
            data = data[data.Date.between('2019-01-01','2025-12-31')].copy()
            assert data.Date.is_monotonic_increasing and data.Date.is_unique
            assert np.isfinite(data.Adjusted).all() and data.Adjusted.min()>0
            assert data.Date.min()>='2019-01-01' and data.Date.max()=='2025-12-31'
            path.write_bytes(payload)
            f = prices / (asset.replace('-','_') + '_adjusted.csv')
            data.to_csv(f,index=False)
            print(asset,len(data),data.Date.min(),data.Date.max(),flush=True)
            return dict(Asset=asset,URL=url,RetrievedUTC=when,Rows=len(data),
                        RawSHA256=hashlib.sha256(payload).hexdigest(),
                        CsvSHA256=hashlib.sha256(f.read_bytes()).hexdigest())
        except (AssertionError,ValueError,TypeError,KeyError,subprocess.CalledProcessError) as exc:
            print(asset, 'download issue',repr(exc),flush=True)
            if trial == 2:
                raise
            time.sleep(3*(trial+1))

if __name__ == '__main__':
    dest = Path(sys.argv[1])
    raw = dest/'raw'
    prices = dest/'prices'
    raw.mkdir(parents=True,exist_ok=True)
    prices.mkdir(parents=True,exist_ok=False)
    with ThreadPoolExecutor(3) as pool:
        rows = list(pool.map(fetch,ASSETS))
    pd.DataFrame(rows).to_csv(dest/'price_sources.csv',index=False)
    for a in ASSETS:
        dates = pd.read_csv(prices / (a.replace('-','_')+'_adjusted.csv')).Date
        if '-' in a:
            assert dates.tolist()==pd.date_range('2019-01-01','2025-12-31').strftime('%Y-%m-%d').tolist()
        else:
            assert dates.equals(pd.read_csv(prices/'PAVE_adjusted.csv').Date)
            assert (dates<'2025-01-01').sum()==1510
    print("Verified nine calendars",flush=True)

