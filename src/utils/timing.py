"""Shared CPU timing wrapper (process_time excludes sleeping/waiting)."""
from dataclasses import dataclass
from time import process_time
from typing import Callable, Generic, TypeVar

T = TypeVar("T")

@dataclass(frozen=True)
class TimedResult(Generic[T]):
    value: T
    seconds: float

def timed(function: Callable[..., T], *args, **kwargs) -> TimedResult[T]:
    start = process_time()
    value = function(*args, **kwargs)
    return TimedResult(value, process_time() - start)
