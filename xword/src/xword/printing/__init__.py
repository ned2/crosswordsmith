"""Trusted physical-page PDF composition (spec D15 / §6.6)."""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal
from enum import Enum

from .. import XwordError


class Paper(Enum):
    a4 = "a4"
    letter = "letter"


class Orientation(Enum):
    portrait = "portrait"
    landscape = "landscape"


class PrintSection(Enum):
    worksheet = "worksheet"
    answer_key = "answer-key"


@dataclass(frozen=True)
class PrintSpec:
    paper: Paper = Paper.a4
    orientation: Orientation = Orientation.portrait
    margin_mm: Decimal = Decimal("12")
    sections: tuple[PrintSection, ...] = (PrintSection.worksheet,)

    def __post_init__(self) -> None:
        if not isinstance(self.paper, Paper):
            raise XwordError("print paper must be a Paper value")
        if not isinstance(self.orientation, Orientation):
            raise XwordError("print orientation must be an Orientation value")
        if not isinstance(self.margin_mm, Decimal):
            raise XwordError("print margin must be a Decimal millimetre value")
        if not self.margin_mm.is_finite():
            raise XwordError("print margin must be finite")
        if self.margin_mm < Decimal("8") or self.margin_mm > Decimal("25"):
            raise XwordError("print margin must be between 8 and 25 mm")
        if self.margin_mm.as_tuple().exponent < -3:
            raise XwordError("print margin may have at most three fractional digits")
        if not isinstance(self.sections, tuple):
            raise XwordError("print sections must be a tuple")
        if not self.sections:
            raise XwordError("print requires at least one section")
        for section in self.sections:
            if not isinstance(section, PrintSection):
                raise XwordError("print sections must contain PrintSection values")
        seen: set[PrintSection] = set()
        for section in self.sections:
            if section in seen:
                raise XwordError(f"duplicate print section: {section.value}")
            seen.add(section)
