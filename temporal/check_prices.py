"""Verify the nine daily calendars and compare 2019–2024 adjusted-price vintages.

Run with Python 3, pandas and NumPy from any directory. Only prices/ feeds
the extension. comparison_prices/ provides historical checks only. Separate
archives for four candidates are proxies for unavailable screening inputs.

R2 denotes the five frozen study files. Proxy A covers SLV and ETH-USD in
a separate cumulative-return archive. Proxy B uses the adjusted column of
an archived multi-market price panel, filtered by symbol for EWZ and INDA.
The comparison_sources.csv inventory identifies each complete source by
name and SHA-256. Its CsvSHA256 column covers the corresponding extract,
restricted to 2019-01-01 through 2024-12-31, preserving decimal strings
and writing Date,Asset,Adjusted with LF line endings. MaxAbsLogReturnDiff
uses natural logs without percentage scaling. MaxAbsRelativePriceDiff is
the maximum of abs(new price / historical price - 1) over the same dates.
"""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
ASSETS = ['PAVE', 'KO', 'BTC-USD', 'PPLT', 'GLD', 'SLV', 'EWZ', 'ETH-USD', 'INDA']
CRYPTO = {'BTC-USD', 'ETH-USD'}
END = '2024-12-31'


def read_prices(folder, asset, digest):
    path = ROOT / folder / (asset.replace('-', '_') + '_adjusted.csv')
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f'Mismatched SHA-256 for {folder}/{path.name}')
    table = pd.read_csv(path, float_precision='round_trip')
    if table.empty or not table.Asset.eq(asset).all():
        raise ValueError(f'Missing or inconsistent asset in {path.name}')
    values = table.set_index('Date').Adjusted
    dates = pd.to_datetime(values.index, format='%Y-%m-%d', errors='raise')
    if not dates.is_unique or not dates.is_monotonic_increasing:
        raise ValueError(f'Duplicate or unsorted dates for {asset} in {folder}')
    if not np.isfinite(values).all() or values.min() <= 0:
        raise ValueError(f'Nonpositive or missing adjusted prices for {asset} in {folder}')
    return values


def compare():
    fresh = pd.read_csv(ROOT / 'price_sources.csv').set_index('Asset', verify_integrity=True)
    archived = pd.read_csv(ROOT / 'comparison_sources.csv').set_index('Asset', verify_integrity=True)
    if set(fresh.index) != set(ASSETS) or set(archived.index) != set(ASSETS):
        raise ValueError('The two source inventories must each contain the nine fixed candidates')
    crypto_days = pd.date_range('2019-01-01', '2025-12-31').strftime('%Y-%m-%d')
    listed_days = read_prices('prices', 'PAVE', fresh.loc['PAVE', 'CsvSHA256']).index
    if (len(listed_days) != 1760 or listed_days[0] != '2019-01-02'
            or listed_days[-1] != '2025-12-31' or (listed_days <= END).sum() != 1510
            or (pd.to_datetime(listed_days).weekday >= 5).any()):
        raise ValueError('Unexpected listed calendar')
    rows = []
    for asset in ASSETS:
        new = read_prices('prices', asset, fresh.loc[asset, 'CsvSHA256'])
        old = read_prices('comparison_prices', asset, archived.loc[asset, 'CsvSHA256'])
        expected = crypto_days if asset in CRYPTO else listed_days
        if not new.index.equals(expected) or len(new) != fresh.loc[asset, 'Rows']:
            raise ValueError(f'New daily calendar mismatch for {asset}')
        common = new.loc[:END]
        if not common.index.equals(old.index):
            raise ValueError(f'Historical dates do not match for {asset}')
        # Difference the log of each series on its own scale and native calendar.
        gaps = np.abs(np.diff(np.log(common.to_numpy())) - np.diff(np.log(old.to_numpy())))
        rows.append(dict(
            Asset=asset, Reference=archived.loc[asset, 'Reference'],
            Start=old.index[0], End=old.index[-1], Prices=len(old), Returns=len(gaps),
            OldDuplicates=int(old.index.duplicated().sum()),
            NewDuplicates=int(new.index.duplicated().sum()),
            DatesIdentical=old.index.equals(common.index), Prices2025=len(new) - len(common),
            MaxAbsLogReturnDiff=gaps.max(), MaxAbsLogReturnDiffDate=old.index[1 + gaps.argmax()],
            MaxAbsRelativePriceDiff=(common / old - 1).abs().max()
        ))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    summary = compare()
    output = ROOT / 'results' / 'overlap.csv'
    output.parent.mkdir(exist_ok=True)
    summary.to_csv(output, index=False)
    print(summary[['Asset', 'Reference', 'Prices', 'MaxAbsLogReturnDiff']].to_string(index=False))
