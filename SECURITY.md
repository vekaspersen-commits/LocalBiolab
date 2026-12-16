# Security Policy

## Reporting a Vulnerability

If you discover a security issue in LocalBiolab or any bundled tool wrapper, please open a GitHub Security Advisory on the repository or contact `vekaspersen@gmail.com`. Please include steps to reproduce and affected tool or version details.

---

## Privacy & Release Integrity

- Official Windows installers (`LocalBiolab-Setup-*.exe`) are built cleanly from tagged commits on the `vekaspersen-commits/LocalBiolab` repository.
- LocalBiolab executes bioinformatics pipelines locally inside isolated WSL2 / Pixi environments, contains no hidden telemetry or tracking, and only connects to external bioinformatics APIs when explicitly triggered by user-configured online tools or update checks.
