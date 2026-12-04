# Security

## Reporting

Report a security problem privately through GitHub:
[Report a vulnerability](https://github.com/PRECISE-research/rtb-filter/security/advisories/new),
or the **Security** tab on this repository. Private reports are visible only to
the maintainers. You need to be signed in to GitHub to open the form. Do not
open a public issue for a security problem.

rtb::Filter is a header-only library that reads no files and opens no network
connections, so the likely problems are memory-safety ones: a filter
configuration or input that makes it read or write out of bounds. A short
program that reproduces it is the most useful thing to include.

This is research software maintained alongside other work, so responses are
best effort. Expect an initial reply within 30 days.

## Supported versions

Fixes go into `main` and are released as a new version. Earlier versions are
not patched.
