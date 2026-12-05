# Security

zpx reads files you may not have made: protein databases, rule files, definition files, and search-space files. A crash, a read or write outside a buffer, a job that never ends, or a file written where you did not ask for one is a security problem when such a file can cause it.

## Report a problem

Report it privately on GitHub: open the repository's [Security tab](https://github.com/eneskemalergin/zpx/security) and choose **Report a vulnerability**. Please do not open a public issue for it.

Include what you can of:

- the output of `zpx --version`, and how it was built
- the command line, or the library call
- the smallest input that shows the problem
- what happened, and what you expected

## Supported versions

Fixes go into the next release. Only the latest release is supported.
