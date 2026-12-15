# Security & Code Signing Policy

## Reporting a Vulnerability

If you discover a security issue in LocalBiolab or any bundled tool wrapper, please open a GitHub Security Advisory on the repository or contact `vekaspersen@gmail.com`. Please include steps to reproduce and affected tool or version details.

---

## Code Signing Policy

Free code signing provided by [SignPath.io](https://signpath.io/), certificate by [SignPath Foundation](https://signpath.org/).

### Project Roles
- **Committers & Reviewers:** Victor Emil Kaspersen (`@vekaspersen-commits`)
- **Approvers:** Victor Emil Kaspersen (`@vekaspersen-commits`)

### Release Integrity & Privacy Guarantees
- All official Windows installers (`LocalBiolab-Setup-*.exe`) submitted for signing are built reproducibly on GitHub Actions from tagged commits on the public `vekaspersen-commits/LocalBiolab` repository.
- LocalBiolab executes bioinformatics pipelines locally inside isolated WSL2 / Pixi environments, contains no hidden telemetry or tracking, and only connects to external bioinformatics APIs when explicitly triggered by user-configured online tools or updates.
