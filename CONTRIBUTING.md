# Contributing to LocalBiolab

Contributions — especially new tool plugins, starter workflows, benchmark reproductions, and viewer/GUI improvements — are welcome!

## Adding a New Bioinformatics Tool

LocalBiolab uses a zero-coupling plugin contract: adding a tool requires **zero edits** to core Python or Rust source code.

1. Read [`ADDING_TOOLS.md`](ADDING_TOOLS.md) for the complete `tool.yaml` specification, typed port names, and beginner-first documentation requirements.
2. Create a self-contained folder under `tools/<category>/<tool-id>/` with `tool.yaml` (and any thin wrapper script if needed).
3. Include accurate `license`, `description.citation`, and `description.docs_url` metadata in `tool.yaml`, and add an entry if needed to [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).
4. Verify locally before opening a PR:
   ```bash
   python3 -m unittest discover -s tests -v
   cargo test --manifest-path desktop/Cargo.toml
   ```

## License

By contributing, you agree that your contributions to LocalBiolab itself will be licensed under the GNU General Public License v3.0 ([`LICENSE`](LICENSE)).
