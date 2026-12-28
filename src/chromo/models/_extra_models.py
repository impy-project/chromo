from chromo.models.dpmjet_rs import DpmjetRS
from chromo.models.dpmjetIII import DpmjetIII19_DEV
from chromo.models.sibyll import (
    Sibyll23c00,
    Sibyll23c01,
    Sibyll23c02,
    Sibyll23c03,
    Sibyll23dStarBar,
    Sibyll23dStarNoEnh,
    Sibyll23dStarRho,
    Sibyll23dStarStrange,
    Sibyll23e2StarOriginal,
    Sibyll23eStarBar,
    Sibyll23eStarBarOriginal,
    Sibyll23eStarNoEnh,
    Sibyll23eStarNoEnhOriginal,
    Sibyll23eStarRho,
    Sibyll23eStarRhoOriginal,
    Sibyll23eStarStrange,
    Sibyll23eStarStrangeOriginal,
    SibyllRS,
)
from chromo.util import deprecated_aliases

__all__ = (
    "DpmjetIII19_DEV",
    "DpmjetRS",
    "Sibyll23c00",
    "Sibyll23c01",
    "Sibyll23c02",
    "Sibyll23c03",
    "Sibyll23dStarBar",
    "Sibyll23dStarNoEnh",
    "Sibyll23dStarRho",
    "Sibyll23dStarStrange",
    "Sibyll23e2StarOriginal",
    "Sibyll23eStarBar",
    "Sibyll23eStarBarOriginal",
    "Sibyll23eStarNoEnh",
    "Sibyll23eStarNoEnhOriginal",
    "Sibyll23eStarRho",
    "Sibyll23eStarRhoOriginal",
    "Sibyll23eStarStrange",
    "Sibyll23eStarStrangeOriginal",
    "SibyllRS",
)

__getattr__ = deprecated_aliases(__name__, {"DpmjetIII193_DEV": "DpmjetIII19_DEV"})
