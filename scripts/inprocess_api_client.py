from __future__ import annotations

import asyncio
from typing import Any

import httpx2


class InProcessApiClient:
    """Small synchronous facade over httpx2's async ASGI transport.

    Starlette's synchronous TestClient relies on an AnyIO blocking portal. Some
    managed execution environments do not support that thread bridge reliably,
    even though the ASGI application itself runs normally. The platform routes
    are async, so tests and build-time benchmarks can exercise the same HTTP
    contracts directly through ASGI without a listening socket or blocking
    portal.
    """

    def __init__(self, app: Any, *, base_url: str = "http://testserver") -> None:
        self.app = app
        self.base_url = base_url

    def __enter__(self) -> "InProcessApiClient":
        return self

    def __exit__(self, *_: Any) -> None:
        return None

    def request(self, method: str, path: str, **kwargs: Any) -> httpx2.Response:
        async def send() -> httpx2.Response:
            transport = httpx2.ASGITransport(app=self.app)
            async with httpx2.AsyncClient(
                transport=transport,
                base_url=self.base_url,
            ) as client:
                return await client.request(method, path, **kwargs)

        return asyncio.run(send())

    def get(self, path: str, **kwargs: Any) -> httpx2.Response:
        return self.request("GET", path, **kwargs)

    def post(self, path: str, **kwargs: Any) -> httpx2.Response:
        return self.request("POST", path, **kwargs)
