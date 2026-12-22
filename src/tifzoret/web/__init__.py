"""Construct the local Tifzoret browser application."""

import os
from pathlib import Path

from flask import Flask, abort, jsonify, request

from . import (
    audits,
    bam_genetics,
    experiment_review,
    figures,
    genes,
    jobs,
    pathways,
    results,
    safety_figure,
    setup,
    studies,
    uploads,
)
from . import study_home


def create_app(study_root=None):
    """Create one workspace app, optionally bound to an isolated study directory."""
    assets = Path(__file__).resolve().parents[1] / "web_assets"
    app = Flask(__name__, static_folder=str(assets), template_folder="templates")
    root = Path(study_root or os.environ.get("TIFZORET_STUDIES", "~/.local/share/tifzoret/studies")).expanduser()
    root.mkdir(parents=True, exist_ok=True)
    app.config.update(STUDY_ROOT=root, MAX_CONTENT_LENGTH=220 * 1024 * 1024, TRUSTED_HOSTS=["localhost", "127.0.0.1"])
    for module in (
        studies,
        setup,
        results,
        genes,
        figures,
        pathways,
        audits,
        bam_genetics,
        safety_figure,
        experiment_review,
        uploads,
        jobs,
        study_home,
    ):
        app.register_blueprint(module.bp)

    @app.before_request
    def local_write():
        if request.method == "POST" and request.headers.get("X-Tifzoret") != "workspace":
            abort(403)

    @app.errorhandler(ValueError)
    def invalid(error):
        return jsonify(error=str(error)), 400

    @app.get("/health")
    def health():
        return "ok"

    return app
