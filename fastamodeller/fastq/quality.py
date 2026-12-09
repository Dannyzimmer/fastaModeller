"""Quality-score models."""

from __future__ import annotations

import random
from typing import Protocol

from ..errors import GenerationError
from .models import QualitySettings


class QualityModel(Protocol):
    def scores(self, rng: random.Random, length: int) -> list[int]:
        ...


class ConstantQuality:
    def __init__(self, value: int) -> None:
        self._value = value

    def scores(self, rng: random.Random, length: int) -> list[int]:
        return [self._value] * length


class ProfileQuality:
    def __init__(self, profile: tuple[int, ...]) -> None:
        if not profile:
            raise GenerationError("Quality profile cannot be empty")
        self._profile = profile

    def scores(self, rng: random.Random, length: int) -> list[int]:
        if length <= len(self._profile):
            return list(self._profile[:length])
        return list(self._profile) + [self._profile[-1]] * (
            length - len(self._profile)
        )


class UniformQuality:
    def __init__(self, minimum: int, maximum: int) -> None:
        self._minimum = minimum
        self._maximum = maximum

    def scores(self, rng: random.Random, length: int) -> list[int]:
        return [rng.randint(self._minimum, self._maximum) for _ in range(length)]


class NormalQuality:
    def __init__(self, mean: float, sd: float, minimum: int, maximum: int) -> None:
        self._mean = mean
        self._sd = sd
        self._minimum = minimum
        self._maximum = maximum

    def scores(self, rng: random.Random, length: int) -> list[int]:
        result = []
        for _ in range(length):
            value = (
                int(round(self._mean))
                if self._sd == 0
                else int(round(rng.normalvariate(self._mean, self._sd)))
            )
            result.append(max(self._minimum, min(self._maximum, value)))
        return result


def quality_model(settings: QualitySettings) -> QualityModel:
    if settings.mode == "constant":
        return ConstantQuality(settings.value)
    if settings.mode == "profile":
        return ProfileQuality(settings.scores)
    if settings.mode == "uniform":
        return UniformQuality(settings.minimum, settings.maximum)
    if settings.mode == "normal":
        return NormalQuality(
            settings.mean,
            settings.sd,
            settings.minimum,
            settings.maximum,
        )
    raise GenerationError(f"Unknown quality mode: {settings.mode}")
