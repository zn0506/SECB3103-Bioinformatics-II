"""STRING/UniProt data acquisition: explicit network step, cached raw responses."""
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests

SPECIES = {
    'human': 9606, 'mouse': 10090, 'rat': 10116, 'bovine': 9913,
    'chicken': 9031, 'african_clawed_frog': 8355, 'zebrafish': 7955,
    'fruit_fly': 7227,
}
STRING_URL = 'https://string-db.org/api/json'
UNIPROT_URL = 'https://rest.uniprot.org/uniprotkb/search'


class APIClient:
    def __init__(self, root: Path, offline: bool = False):
        self.root = Path(root)
        self.raw = self.root / 'raw'
        self.raw.mkdir(parents=True, exist_ok=True)
        self.offline = offline
        self.last_string = 0.0
        self.last_uniprot = 0.0
        self.session = requests.Session()
        self.session.headers.update({'User-Agent': 'SECB3103-conservation-student/1.0'})

    def fetch(self, service: str, name: str, url: str, params: dict):
        path = self.raw / f'{service}_{name}.json'
        if path.exists():
            cached = json.loads(path.read_text(encoding='utf8'))
            if cached['params'] != params:
                raise ValueError(f'Cache parameter mismatch for {path}. Use an empty seed cache.')
            return cached['response']
        if self.offline:
            raise FileNotFoundError(f'Offline cache missing: {path}')
        
        # Control the request interval for each database.
        if service == 'string':
            interval = 1
            last_request = self.last_string
        else:
            interval = 2
            last_request = self.last_uniprot

        elapsed = time.monotonic() - last_request

        if last_request and elapsed < interval:
            time.sleep(interval - elapsed)

        # Retry when the server temporarily limits requests.
        for attempt in range(5):
            print(f'Retrieving {service}: {name}', flush=True)

            response = self.session.get(
                url,
                params=params,
                timeout=60
            )

            if service == 'string':
                self.last_string = time.monotonic()
            else:
                self.last_uniprot = time.monotonic()

            if response.status_code != 429:
                response.raise_for_status()
                break

            if attempt == 4:
                response.raise_for_status()

            retry_after = response.headers.get('Retry-After', '')

            if retry_after.isdigit():
                wait_time = max(int(retry_after), 1)
            else:
                wait_time = 60 * (2 ** attempt)

            print(
                f'Rate limit reached. Retrying in {wait_time} seconds.',
                flush=True
            )
            time.sleep(wait_time)

        data = response.json()

        path.write_text(json.dumps({'retrieved_utc': datetime.now(timezone.utc).isoformat(),
                                    'url': url, 'params': params, 'response': data}, indent=2),
                        encoding='utf8')
        return data


def retrieve_ppi_string(target_protein: str, client: APIClient | None = None, limit: int = 500) -> pd.DataFrame:
    """All returned human partners >=0.7, sorted stably by combined confidence."""
    if client is None:
        client = APIClient(Path(__file__).resolve().parents[1] / 'data' / target_protein.upper())
    params = {'identifiers': target_protein.upper(), 'species': 9606,
              'required_score': 700, 'limit': limit,
              'caller_identity': 'SECB3103_Conservation_App'}
    data = client.fetch('string', 'partners', f'{STRING_URL}/interaction_partners', params)
    frame = pd.DataFrame(data)
    if frame.empty:
        raise ValueError(f'No STRING partners returned for {target_protein}')
    frame = frame.loc[frame['score'].astype(float) >= .7].copy()
    frame['score'] = frame['score'].astype(float)
    return frame.sort_values('score', ascending=False, kind='stable').reset_index(drop=True)


def reviewed_sequences(gene: str, client: APIClient) -> dict:
    """Exactly named gene, reviewed UniProtKB sequences from the eight requested taxa."""
    result = {}
    for species_name, taxon in SPECIES.items():
        params = {'query': f'(gene_exact:{gene}) AND (organism_id:{taxon}) AND (reviewed:true)',
                  'format': 'json', 'size': 100}
        data = client.fetch('uniprot', f'{gene}_{taxon}', UNIPROT_URL, params)
        entries = data.get('results', [])
        # Confirm exact primary OR synonym from structured gene names; prefer exact primary name.
        def match(entry):
            genes = entry.get('genes', [])
            return any(gene.upper() == item.get('value', '').upper()
                       for g in genes for item in
                       ([g.get('geneName', {})] + g.get('synonyms', []) + g.get('orderedLocusNames', [])))
        entries = [entry for entry in entries if match(entry)]
        entries.sort(key=lambda entry: (
            not any(gene.upper() == g.get('geneName', {}).get('value', '').upper()
                    for g in entry.get('genes', [])),
            entry['primaryAccession']))
        if entries:
            chosen = entries[0]
            result[species_name] = {'accession': chosen['primaryAccession'],
                'sequence': chosen['sequence']['value'], 'length': chosen['sequence']['length'],
                'taxon': taxon, 'gene': gene}
    return result


def retrieve_network(proteins: list[str], client: APIClient) -> pd.DataFrame:
    params = {'identifiers': '\r'.join(proteins), 'species': 9606,
              'required_score': 700, 'caller_identity': 'SECB3103_Conservation_App'}
    rows = client.fetch('string', 'network', f'{STRING_URL}/network', params)
    frame = pd.DataFrame(rows)
    if frame.empty:
        return pd.DataFrame(columns=['preferredName_A', 'preferredName_B', 'score'])
    frame['score'] = frame['score'].astype(float)
    chosen = {p.upper() for p in proteins}
    return frame.loc[(frame.score >= .7) &
                     frame.preferredName_A.str.upper().isin(chosen) &
                     frame.preferredName_B.str.upper().isin(chosen)].reset_index(drop=True)


def retrieve_dataset(seed: str, root: Path, offline: bool = False):
    """Cache each response; select the first 20 qualifying candidates in STRING order."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    manifest = root / 'dataset.json'
    if manifest.exists():
        return json.loads(manifest.read_text(encoding='utf8'))
    client = APIClient(root, offline=offline)
    partners = retrieve_ppi_string(seed, client)
    accepted = [seed]
    families = {}
    skipped = []
    # Seed must have a suitable reviewed human reference too.
    for gene in [seed] + [str(row.preferredName_B if str(row.preferredName_A).upper() == seed.upper()
                                    else row.preferredName_A) for row in partners.itertuples(index=False)]:
        if gene.upper() in {name.upper() for name in families} or gene.upper() in {x.upper() for x in skipped}:
            continue
        family = reviewed_sequences(gene, client)
        valid = len(family) >= 3 and 'human' in family and family['human']['length'] <= 1000
        if not valid:
            if gene.upper() == seed.upper():
                raise ValueError(f'Seed {seed} does not meet reviewed-sequence selection rules')
            skipped.append(gene)
            continue
        families[gene] = family
        if gene.upper() != seed.upper():
            accepted.append(gene)
        if len(accepted) == 21:
            break
    if len(accepted) != 21:
        raise ValueError(f'Found only {len(accepted)-1} eligible partners among '
                         f'{len(partners)} returned. Increase STRING limit in retrieve_ppi_string.')
    network = retrieve_network(accepted, client)
    result = {'seed': seed, 'retrieved_utc': datetime.now(timezone.utc).isoformat(),
              'proteins': accepted, 'skipped': skipped, 'families': families,
              'partners': partners.to_dict(orient='records'),
              'network': network.to_dict(orient='records')}
    manifest.write_text(json.dumps(result, indent=2), encoding='utf8')
    return result
