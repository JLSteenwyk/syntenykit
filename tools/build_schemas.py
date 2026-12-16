"""Regenerate standalone, offline response schemas for the installed package."""

import json
from pathlib import Path


def obj(**fields):
    return dict(
        type="object",
        required=list(fields),
        properties=fields,
        additionalProperties=False,
    )


def array(items):
    return {"type": "array", "items": items}


def nullable(schema):
    return {"anyOf": [schema, {"type": "null"}]}


COUNT = dict(type="integer", minimum=0)
POSITIVE = dict(type="integer", minimum=1)
TEXT = dict(type="string", minLength=1)
DIAGNOSTIC = obj(
    code=dict(type="string", pattern="^[EW]_[A-Z_]+$"),
    message=TEXT,
    line=nullable(POSITIVE),
    block_id=nullable(COUNT),
)
TOTALS = dict(blocks=COUNT, anchor_rows=COUNT)
CONTENT = {"type": ["string", "null"]}
HEADER = obj(
    line=POSITIVE,
    block_id=COUNT,
    score=nullable(TEXT),
    e_value=nullable(TEXT),
    n=POSITIVE,
    sequence_a=nullable(TEXT),
    sequence_b=nullable(TEXT),
    orientation={"enum": ["plus", "minus", None]},
)
ANCHOR = obj(
    line=POSITIVE, block_id=COUNT, index=COUNT, gene_a=TEXT, gene_b=TEXT, value=TEXT
)
PAIR_COUNTS = obj(**TOTALS, distinct_pairs=COUNT, ambiguous=COUNT, unmapped=COUNT)
TRACKS = obj(**TOTALS, panels=COUNT, repeated_loci=COUNT, content=CONTENT)
PARTNER = obj(
    partner=TEXT,
    sequence=TEXT,
    focal_flanks=COUNT,
    partner_flanks=COUNT,
    distinct_links=COUNT,
    forward=COUNT,
    reverse=COUNT,
    order={"enum": ["forward", "reverse", "tie", "unsupported"]},
    score=nullable(dict(type="number", minimum=0, maximum=1)),
    multi_partner_loci=COUNT,
    membership=nullable(
        obj(shared=COUNT, disjoint=COUNT, ambiguous=COUNT, unmapped=COUNT)
    ),
)
DATA = {
    "phylogeny": obj(
        reference=TEXT,
        tips=POSITIVE,
        loci=COUNT,
        characters=COUNT,
        flank=POSITIVE,
        rate=dict(type="number", exclusiveMinimum=0),
        cutoff=dict(type="number", exclusiveMinimum=0.5, maximum=1),
        unit_edges={"type": "boolean"},
        content=CONTENT,
    ),
    "duplicates": obj(
        reference=TEXT,
        species=array(TEXT),
        flank=POSITIVE,
        max_gap=COUNT,
        families=COUNT,
        candidates=COUNT,
        matched_families=COUNT,
        tests=COUNT,
        content=CONTENT,
    ),
    "benchmark": obj(
        kind={"enum": ["validation", "comparison"]},
        datasets=POSITIVE,
        rows=POSITIVE,
        content=CONTENT,
    ),
    "multispecies": obj(
        reference=TEXT,
        species=array(TEXT),
        loci=COUNT,
        informative_loci=COUNT,
        tested=COUNT,
        flank=POSITIVE,
        threshold=dict(type="number", exclusiveMinimum=0, maximum=1),
        permutations=COUNT,
        seed=dict(type="integer"),
        stratum_size=COUNT,
        content=CONTENT,
    ),
    "breakpoints": obj(
        **TOTALS, retained=COUNT, excluded=COUNT, candidates=COUNT, content=CONTENT
    ),
    "landscape": obj(
        loci=COUNT,
        scored=COUNT,
        sequences=COUNT,
        bin_size=POSITIVE,
        troughs=COUNT,
        flank=COUNT,
        content=CONTENT,
    ),
    "conservation": {
        "oneOf": [
            obj(
                **TOTALS,
                flank=COUNT,
                loci=COUNT,
                comparisons=COUNT,
                scored=COUNT,
                content=CONTENT,
            ),
            obj(
                **TOTALS,
                gene=TEXT,
                sequence=nullable(TEXT),
                flank=COUNT,
                partners=array(PARTNER),
            ),
        ]
    },
    "stack": TRACKS,
    "neighborhood": TRACKS,
    "network": obj(
        **TOTALS,
        nodes=COUNT,
        edges=COUNT,
        components=COUNT,
        largest_component=COUNT,
        self_loops=COUNT,
        content=CONTENT,
    ),
    "compare": obj(
        by={"enum": ["gene", "group"]},
        left=PAIR_COUNTS,
        right=PAIR_COUNTS,
        shared_pairs=COUNT,
        left_only_pairs=COUNT,
        right_only_pairs=COUNT,
        jaccard=nullable(dict(type="number", minimum=0, maximum=1)),
        agree=COUNT,
        opposite=COUNT,
        unresolved=COUNT,
        content=CONTENT,
    ),
    "annotate": obj(
        **TOTALS,
        content=CONTENT,
        shared=COUNT,
        ambiguous=COUNT,
        disjoint=COUNT,
        unmapped=COUNT,
    ),
    "plot": obj(
        **TOTALS,
        kind={"enum": ["sizes", "dotplot", "links", "map", "matrix"]},
        content=CONTENT,
    ),
    "validate": obj(**TOTALS),
    "stats": obj(
        **TOTALS,
        distinct_gene_ids=COUNT,
        plus_blocks=COUNT,
        minus_blocks=COUNT,
        min_anchors=nullable(POSITIVE),
        max_anchors=nullable(POSITIVE),
        mean_anchors=nullable(dict(type="number", minimum=1)),
    ),
    "inspect": obj(
        **TOTALS, records=array(obj(header=HEADER, anchors=nullable(array(ANCHOR))))
    ),
    "filter": obj(**TOTALS, content=CONTENT),
    "export": obj(**TOTALS, content=CONTENT),
}


DATA["stats"]["properties"]["unknown_blocks"] = POSITIVE


def response(command, data):
    issues = array({"$ref": "#/$defs/diagnostic"})
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "title": f"SyntenyKIT {command} response v1",
        "$defs": {"diagnostic": DIAGNOSTIC},
        **obj(
            schema_version={"const": "1"},
            tool_version=TEXT,
            command={"const": command},
            ok={"type": "boolean"},
            data={},
            warnings=issues,
            errors=issues,
        ),
        "oneOf": [
            dict(properties=dict(ok={"const": True}, data=data, errors={"const": []})),
            dict(
                properties=dict(
                    ok={"const": False},
                    data={"const": None},
                    warnings={"const": []},
                    errors=dict(minItems=1, maxItems=1),
                )
            ),
        ],
    }


if __name__ == "__main__":
    target = Path(__file__).resolve().parents[1] / "src" / "syntenykit" / "schemas"
    for name, data in DATA.items():
        (target / f"{name}.json").write_text(
            json.dumps(response(name, data), indent=2) + "\n", encoding="utf-8"
        )
