"""Assert actual synthetic SV XY exclusions without imputing missing GTs."""
import argparse
import json
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, required=True)
    args = parser.parse_args()
    checked = 0
    for mask in ['false', 'true']:
        for sex in ['male', 'female']:
            for merger in ['jasmine', 'survivor']:
                path = args.directory / f'results-{mask}' / sex / 'sv' / merger / 'python/metrics.json'
                data = json.loads(path.read_text())
                strata = data['strata']
                assert data['total'] == 5, path
                assert strata['region:X_PAR'] == {'not_evaluable': 2}, path
                reason = 'par_requires_ypar_masked' if mask == 'false' else 'required_gt_missing'
                assert strata[f'reason:{reason}']['not_evaluable'] >= 2, path
                assert data['violation'] == (1 if sex == 'female' else 0), path
                checked += 1
    print(f'{checked} SV XY sex/mask/merger outputs passed')


if __name__ == '__main__':
    main()
