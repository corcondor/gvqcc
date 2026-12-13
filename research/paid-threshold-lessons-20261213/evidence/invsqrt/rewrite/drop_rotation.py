"""Can the submitted rotation basis lose one coefficient and still fit full-domain tolerance?"""
import argparse
import json
from pathlib import Path

import kickmix
import numpy as np

from margin_columns import fixed_prefix, initial, validate_fit, synthesis_cost


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parent',type=Path)
    parser.add_argument('receipt',type=Path)
    args=parser.parse_args()
    lines=str(kickmix.Circuit.from_file(str(args.parent))).splitlines()
    _,features,angles,error,tol=fixed_prefix(lines[23:])
    current=int((tol-np.abs(error)).min())
    results=[]
    for j,(at,power) in enumerate(angles):
        correction=round((power-round(power/2)*2)*(1<<63))
        residual=error.copy()
        residual[features[j]]-=correction
        columns=features[:j]+features[j+1:]
        margin,deltas,converged=validate_fit(columns,residual,tol,initial(residual,tol))
        fee=synthesis_cost(margin,len(columns))-synthesis_cost(current,len(angles))
        row=dict(index=j,operation=at,removed_coefficient_units=correction,
                 fixed64_minimum_margin=margin,converged=converged,
                 equivalent_synthesis_delta=fee if np.isfinite(fee) else None)
        results.append(row)
        print(row,flush=True)
    args.receipt.write_text(json.dumps(dict(baseline_margin=current,results=results),indent=2)+'\n')


if __name__=='__main__':main()
