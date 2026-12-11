"""Top-level ASGI entrypoint for Vercel FastAPI deployment and `uvicorn app:app`."""

from chemsim.api import app

__all__ = ["app"]
