"""Strict parsing and shared evidence contracts for the standalone v3 release."""
import json
import math
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
ARXIV = 'evidence_unified_arxiv_v3.json'
ID = re.compile(r'\d{4}\.\d{4,5}v[1-9]\d*')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique_pairs(pairs):
    result = {}
    for k, v in pairs:
        require(k not in result, f'duplicate JSON key {k}')
        result[k] = v
    return result


def finite_float(x):
    number = float(x)
    require(math.isfinite(number), f'invalid number {x}')
    return number


def read(name):
    return json.loads((ROOT/name).read_text(encoding='utf-8'),
                      object_pairs_hook=unique_pairs, parse_float=finite_float,
                      parse_constant=finite_float)


def encode(value):
    return (json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)+'\n').encode()


def pinned_ids():
    items = read('arxiv_ids.json')
    require(isinstance(items, list) and items, 'empty pin list')
    seen = set()
    for item in items:
        require(ID.fullmatch(item), f'unversioned ID {item}')
        base = item.split('v')[0]
        require(base not in seen, f'duplicate or conflicting arXiv pin {item}')
        seen.add(base)
    return items


def tier(problem):
    value = problem['millennium_tier']
    require(value in ('Tier-M1', 'Tier-M2', 'Tier-M3'), f'invalid tier {value}')
    return value


def status(problem):
    value = problem['still_open_audit_status']
    require(value in ('GENUINELY_OPEN', 'PARTIALLY_NARROWED_STILL_OPEN',
                      'CONTESTED_2026'), f'invalid status {value}')
    return value


def feasibility(problem):
    value = problem['attack_feasibility_theory_public_data'].split(' — ', 1)[0]
    require(value in ('HIGH_THEORY_OR_PUBLIC_DATA', 'MEDIUM_THEORY_OR_PUBLIC_DATA',
                      'LOW_THEORY_OR_PUBLIC_DATA'), f'invalid feasibility {value}')
    return value.split('_', 1)[0]
