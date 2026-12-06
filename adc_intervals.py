"""Compute a threshold-spacing confidence interval from a JSON histogram file."""
import argparse
import json
from fractions import Fraction
from pathlib import Path

try:
    from inference import joint, project, histogram_bands, Empty
except ImportError:
    from inference.inference import joint, project, histogram_bands, Empty

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, help="JSON containing histograms and offset_bounds")
    parser.add_argument("lower_index", type=int, help="zero-based lower transition index")
    parser.add_argument("upper_index", type=int, help="zero-based upper transition index")
    parser.add_argument("--alpha", type=Fraction, default=Fraction(1,20))
    args = parser.parse_args()
    data = json.loads(args.file.read_text(),parse_float=Fraction)
    bands = histogram_bands(data["histograms"],args.alpha)
    offsets = data["offset_bounds"]
    k = len(bands)
    if not 0 <= args.lower_index < args.upper_index < k:
        parser.error(f"transition indices must satisfy 0 <= i < j < {k}")
    objective = [0]*(k+len(offsets))
    objective[args.lower_index], objective[args.upper_index] = -1, 1
    try:
        lo,hi = project(joint(bands,offsets),objective)
    except Empty:
        print(json.dumps({"status":"empty_joint_region"}))
        return
    def endpoint(pair):
        value,attained = pair
        return {"value":str(value) if value is not None else None, "attained":attained}
    print(json.dumps({"status":"feasible","lower":endpoint(lo),"upper":endpoint(hi),
                      "simultaneous_confidence_at_least":str(1-args.alpha)}))

if __name__=="__main__":
    main()
