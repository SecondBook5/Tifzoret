"""WSGI entry point used by the local Gunicorn deployment."""

from tifzoret.web import create_app

app = create_app()
