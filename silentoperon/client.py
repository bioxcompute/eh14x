"""HTTP client for the EH14 X API. Standard library only, on purpose.

A client that needs six dependencies is a client that breaks on someone else's
machine six months from now. This uses urllib, so it works wherever Python
works.
"""

from __future__ import annotations

import json
import os
import time
import urllib.error
import urllib.request
from typing import Any

BASE = os.environ.get("BIOX_API_BASE", "https://bioxcompute.com")
AGENT = "silentoperon-python/0.1.0"


class SilentOperonError(RuntimeError):
    """The API said no, and the message says why."""


class Client:
    """Every call returns the parsed JSON, and carries the release that made it.

    That release string is worth keeping. Quote it in a paper and the same
    request returns the same answer later, against the same model.
    """

    def __init__(self, api_key: str | None = None, base: str = BASE,
                 timeout: float = 120.0, retries: int = 3):
        self.api_key = api_key or os.environ.get("SILENT_OPERON_API_KEY")
        if not self.api_key:
            raise SilentOperonError(
                "No API key. Request one at https://bioxcompute.com/key and set it:\n"
                "    export SILENT_OPERON_API_KEY=...")
        self.base = base.rstrip("/")
        self.timeout = timeout
        self.retries = retries

    # -- the calls ---------------------------------------------------------

    def models(self) -> dict[str, Any]:
        """What the model can do, and which release you are talking to."""
        return self._get("/v1/models")

    def score(self, sequence: str, place: bool = True,
              per_base: bool = True) -> dict[str, Any]:
        """How expected is every base of a marker-gene sequence?

        The `conservation` field is the one to reach for: one number per base,
        high where the position is hard to vary. Those are the stretches that
        stayed the same across species, which is where a primer binds.
        """
        return self._post("/v1/sequence/score",
                          {"sequence": sequence, "place": place,
                           "per_base": per_base})

    def score_many(self, sequences: list[str]) -> dict[str, Any]:
        """Up to 200 sequences in one call."""
        return self._post("/v1/sequence/score", {"sequences": list(sequences)})

    def chimera(self, sequence: str | None = None,
                sequences: list[str] | None = None) -> dict[str, Any]:
        """Is this barcode read a real organism, or a PCR artefact?

        Give one `sequence` or up to 200 `sequences`. Every answer carries the
        AUC on held-out taxa, the floor, and the comparison against UCHIME, so
        the number travels with the call instead of living in a README.

        The head was trained on 250 to 332 bases. A read outside that range
        comes back refused rather than scored.
        """
        if (sequence is None) == (sequences is None):
            raise ValueError("give either `sequence` or `sequences`")
        body = {"sequence": sequence} if sequence is not None \
            else {"sequences": list(sequences or [])}
        return self._post("/v1/sequence/chimera", body)

    def generate(self, sequence: str = "", num_tokens: int = 200,
                 temperature: float = 0.9, top_k: int = 4,
                 top_p: float = 1.0, organism: str | None = None) -> dict[str, Any]:
        """Continue a sequence, or write one for a lineage."""
        body = {"sequence": sequence, "num_tokens": int(num_tokens),
                "temperature": float(temperature), "top_k": int(top_k),
                "top_p": float(top_p)}
        if organism:
            body["organism"] = organism
        return self._post("/v1/sequence/generate", body)

    def design(self, genus: str | None = None, rounds: int = 6) -> dict[str, Any]:
        """Write a detection probe for a pathogen.

        Call without `genus` to see which targets it answers for. What comes
        back is a candidate, not a validated assay, and every answer says so.
        """
        body: dict[str, Any] = {"rounds": int(rounds)}
        if genus:
            body["genus"] = genus
        return self._post("/v1/design", body)

    def targets(self) -> list[dict[str, Any]]:
        """The pathogens `design` will answer for."""
        return self.design().get("targets", [])

    # -- plumbing ----------------------------------------------------------

    def _get(self, path: str) -> dict[str, Any]:
        return self._send(urllib.request.Request(
            self.base + path, headers=self._headers()))

    def _post(self, path: str, body: dict[str, Any]) -> dict[str, Any]:
        return self._send(urllib.request.Request(
            self.base + path, json.dumps(body).encode(),
            {**self._headers(), "Content-Type": "application/json"}))

    def _headers(self) -> dict[str, str]:
        return {"Authorization": f"Bearer {self.api_key}", "User-Agent": AGENT}

    def _send(self, request) -> dict[str, Any]:
        wacht = 1.0
        for poging in range(self.retries):
            try:
                with urllib.request.urlopen(request, timeout=self.timeout) as r:
                    return json.loads(r.read())
            except urllib.error.HTTPError as exc:
                body = exc.read().decode(errors="replace")
                try:
                    melding = json.loads(body).get("error", body)
                except json.JSONDecodeError:
                    melding = body[:300]
                # 429 and 5xx are worth waiting out; a 400 will not fix itself.
                if exc.code in (429, 500, 502, 503, 504) and poging < self.retries - 1:
                    time.sleep(wacht)
                    wacht *= 2
                    continue
                raise SilentOperonError(f"HTTP {exc.code}: {melding}") from None
            except (urllib.error.URLError, TimeoutError) as exc:
                if poging < self.retries - 1:
                    time.sleep(wacht)
                    wacht *= 2
                    continue
                raise SilentOperonError(f"Could not reach {self.base}: {exc}") from None
        raise SilentOperonError("unreachable")
