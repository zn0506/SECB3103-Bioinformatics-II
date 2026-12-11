"""Run once online to generate complete locally reproducible results."""
import argparse
import json
from datetime import datetime, timezone
from pathlib import Path

from A1.conservation.analysis import build_msa, conservation_score, sp_score
from A1.conservation.retrieve import retrieve_dataset


def prepare(seed: str, data_base=Path(__file__).resolve().parents[1] / 'data', offline=False):
    root = Path(data_base) / seed.upper()
    dataset = retrieve_dataset(seed.upper(), root, offline=offline)
    cache = root / 'results.json'
    if cache.exists():
        return json.loads(cache.read_text(encoding='utf8'))
    alignments = {}
    summaries = {}
    for gene in dataset['proteins']:
        family = dataset['families'][gene]
        alignment = build_msa({species: item['sequence'] for species, item in family.items()})
        alignments[gene] = alignment
        summaries[gene] = {'conservation': conservation_score(alignment),
                           'sp_score': sp_score(alignment),
                           'species_count': len(family),
                           'alignment_length': len(next(iter(alignment.values())))}
        print(f"{gene}: {len(family)} species; conservation {summaries[gene]['conservation']:.4f}", flush=True)
    result = {'seed': seed.upper(), 'computed_utc': datetime.now(timezone.utc).isoformat(),
              'summaries': summaries, 'alignments': alignments}
    cache.write_text(json.dumps(result), encoding='utf8')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--seed', default='MAPK1')
    parser.add_argument('--data', default=str(Path(__file__).resolve().parents[1] / 'data'))
    parser.add_argument('--offline', action='store_true')
    args = parser.parse_args()
    prepare(args.seed, Path(args.data), args.offline)
