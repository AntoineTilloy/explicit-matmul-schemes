"""Exact coefficient access to the rectangular LITA family G(D; t) (restrictions of odd LITA(2D+1)).

The scheme is regenerated from the pinned generators (sources/lita_rect_current.py on top of the
unmodified sources/lita_odd_current.py); the number of products is counted on the generated object.
Generation is deferred until a coefficient or the count is requested and is cached per process.
"""
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

from .sources import lita_odd_current as odd_source
from .sources import lita_rect_current as source


def source_digests():
    return (sha256(Path(source.__file__).read_bytes()).hexdigest(),
            sha256(Path(odd_source.__file__).read_bytes()).hexdigest())


@lru_cache(maxsize=1)
def _generate(D, t):
    n, products = source.rect_lita(D, t)
    return n, tuple(products)


class RectLITAFamily:
    """Return exact U/V/W terms of G(D; t), with W in output row/column convention."""

    def __init__(self, D, t, source_sha256, odd_source_sha256, rank):
        if (source_sha256, odd_source_sha256) != source_digests():
            raise ValueError("rectangular LITA source SHA256 mismatch")
        self.D = int(D)
        self.t = tuple(int(x) for x in t)
        self.dims = source.dims(self.D, self.t)
        self.rank = int(rank)
        self._products = None

    def products(self):
        if self._products is None:
            n, products = _generate(self.D, self.t)
            if n != self.dims or len(products) != self.rank:
                raise ArithmeticError(f"G({self.D};{self.t}): generated rank {len(products)}, declared {self.rank}")
            self._products = products
        return self._products

    def count(self):
        """Number of products, counted on the generated object (raises on mismatch with the declared rank).
        The generated products are kept only if coefficients were already requested (bounded memory in audits)."""
        if self._products is not None:
            return len(self._products)
        n, products = source.rect_lita(self.D, self.t)
        if n != self.dims or len(products) != self.rank:
            raise ArithmeticError(f"G({self.D};{self.t}): generated rank {len(products)}, declared {self.rank}")
        return len(products)

    def term(self, t):
        if type(t) is not int or not 0 <= t < self.rank:
            raise IndexError(t)
        u, v, w, coefficient = self.products()[t]
        nI, nJ, nK = self.dims
        return ({divmod(k, nJ): Fraction(x) for k, x in u},
                {divmod(k, nK): Fraction(x) for k, x in v},
                {(k % nI, k // nI): coefficient * x for k, x in w})
