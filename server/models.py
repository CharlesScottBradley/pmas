"""Pydantic request/response models for the PMAS API.

Request models validate input shape before the underlying tool sees the
data. Response models are documentation-only — endpoints return
`dict[str, Any]` (the dataclass `.to_dict()` outputs from the underlying
tools) so the existing tool-level invariants drive the response shape.
"""

from __future__ import annotations

from typing import Any

from pydantic import BaseModel, Field, field_validator

from server.runtime import list_score_functions


# ---------------------------------------------------------------------------
# Request models.
# ---------------------------------------------------------------------------


class ScoreRequest(BaseModel):
    sequence: str = Field(
        ...,
        description="Single-letter amino-acid sequence (e.g. KLVFFAE).",
        min_length=1,
        max_length=10000,
        examples=["KLVFFAE"],
    )
    score_fn: str = Field(
        default="amyloid_v1",
        description="Score function name. Default: amyloid_v1.",
        examples=["amyloid_v1"],
    )

    @field_validator("score_fn")
    @classmethod
    def _check_score_fn(cls, v: str) -> str:
        valid = list_score_functions()
        if v not in valid:
            raise ValueError(f"Unknown score_fn '{v}'. Valid: {valid}")
        return v


class MutateRequest(BaseModel):
    sequence: str = Field(
        ...,
        description="Wildtype amino-acid sequence.",
        min_length=1,
        max_length=10000,
        examples=["DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"],
    )
    mutations: str = Field(
        ...,
        description="Comma- or whitespace-separated mutation spec, e.g. 'F4A' or 'F4A,V3I'.",
        min_length=2,
        max_length=2000,
        examples=["E22Q"],
    )
    score_fn: str = Field(
        default="amyloid_v1",
        description="Score function name.",
        examples=["amyloid_v1"],
    )

    @field_validator("score_fn")
    @classmethod
    def _check_score_fn(cls, v: str) -> str:
        valid = list_score_functions()
        if v not in valid:
            raise ValueError(f"Unknown score_fn '{v}'. Valid: {valid}")
        return v


class StructuralContextRequest(BaseModel):
    sequence: str = Field(
        ...,
        min_length=1,
        max_length=10000,
        description="Amino-acid sequence to annotate.",
        examples=["DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"],
    )
    mutations: str | None = Field(
        default=None,
        description="Optional mutation spec. If supplied, returns class-flip diff and narrative tag.",
        examples=["E22Q"],
    )
    hex_delta: float = Field(
        default=0.0,
        description="PMAS hex-score delta for the mutation; used to label the narrative tag.",
        examples=[0.041],
    )


class CoaggregateRequest(BaseModel):
    seq_a: str = Field(
        ...,
        min_length=1,
        max_length=10000,
        description="Sequence A (one-letter codes).",
        examples=["DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"],
    )
    seq_b: str = Field(
        ...,
        min_length=1,
        max_length=10000,
        description="Sequence B (one-letter codes).",
        examples=["MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA"],
    )
    label_a: str = Field(default="seq_a", description="Label for sequence A.")
    label_b: str = Field(default="seq_b", description="Label for sequence B.")
    score_fn: str = Field(
        default="amyloid_v1",
        description="Score function name.",
    )
    weight_class: float = Field(
        default=0.50, ge=0.0, le=1.0,
        description="Weight on Chou-Fasman class match (default 0.50).",
    )
    weight_chemistry: float = Field(
        default=0.40, ge=0.0, le=1.0,
        description="Weight on 4-feature chemistry similarity (default 0.40).",
    )
    weight_identity: float = Field(
        default=0.10, ge=0.0, le=1.0,
        description="Weight on residue identity (default 0.10).",
    )
    compat_threshold: float = Field(
        default=0.75, ge=0.0, le=1.0,
        description="Similarity above which a hex pair is marked compatible.",
    )

    @field_validator("score_fn")
    @classmethod
    def _check_score_fn(cls, v: str) -> str:
        valid = list_score_functions()
        if v not in valid:
            raise ValueError(f"Unknown score_fn '{v}'. Valid: {valid}")
        return v


class VisualizeRequest(BaseModel):
    sequence: str = Field(
        ...,
        min_length=6,
        max_length=10000,
        description="Sequence to plot (must be at least HEX = 6 residues).",
        examples=["DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"],
    )
    mutations: str | None = Field(
        default=None,
        description="Optional WT/MT overlay mutations.",
        examples=["E22Q"],
    )
    components: bool = Field(
        default=False,
        description="Render the 5-panel component breakdown.",
    )
    anchor_shading: bool = Field(
        default=False,
        description="Shade beta-anchor cluster regions on the score panel.",
    )
    z_impedance: bool = Field(
        default=False,
        description="Add a per-residue mechanical-impedance panel beneath the score panel.",
    )
    with_classes: bool = Field(
        default=True,
        description="Color x-tick residues by Chou-Fasman class (default true).",
    )
    score_fn: str = Field(
        default="amyloid_v1",
        description="Score function name.",
    )
    format: str = Field(
        default="png",
        description="Output format: png, svg, or pdf.",
    )
    dpi: int = Field(
        default=150, ge=50, le=600,
        description="Image DPI (50 to 600).",
    )

    @field_validator("score_fn")
    @classmethod
    def _check_score_fn(cls, v: str) -> str:
        valid = list_score_functions()
        if v not in valid:
            raise ValueError(f"Unknown score_fn '{v}'. Valid: {valid}")
        return v

    @field_validator("format")
    @classmethod
    def _check_format(cls, v: str) -> str:
        v = v.lower().strip()
        if v not in ("png", "svg", "pdf"):
            raise ValueError(f"Unsupported format '{v}'; use png, svg, or pdf")
        return v


# ---------------------------------------------------------------------------
# Response models (documentation-only; endpoints return dicts directly).
# ---------------------------------------------------------------------------


class HealthResponse(BaseModel):
    status: str = Field(default="ok")
    version: str
    schema_version: str | int
    score_functions: list[str]
    calibration: dict[str, Any]


class VersionResponse(BaseModel):
    version: str
    schema_version: str | int
    score_functions: list[str]
    parameter_table_sha256: str


class ErrorResponse(BaseModel):
    detail: str
    error_type: str = Field(default="ValueError")
