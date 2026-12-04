# LibPoly licensing and third-party material

## Project license, including Polyxx

LibPoly is licensed under the GNU Lesser General Public License, version 3 or
any later version (LGPL-3.0-or-later). `LICENCE` contains the LGPLv3 text, and
the project's source-file notices, including the one in `include/poly.h`, grant
version 3 or any later version. LGPLv3 incorporates the terms of GPLv3 with
additional permissions, so the GPLv3 text is provided as `licenses/GPL-3.0.txt`.

The project license covers both the C library and the Polyxx C++ wrapper
(`src/polyxx/`, `include/polyxx/` and `include/polyxx.h`), including Polyxx
files without a license header of their own. The same was true at LibPoly
v0.2.1, commit `3d5e6fbd98639cb0941b029e23ca17c0e3c4a80a`. This clarifies the
existing grant; it is not a new choice of license. The third-party material
listed below keeps its own terms.

Polyxx was contributed through pull request #25 and later contributions, all
made while the LGPL project license was in place. GitHub's terms of service in
effect for the initial contribution expressly addressed contributions under a
repository's license, subject to any separate agreement that supersedes those
terms. No other license for Polyxx was found in the repository history and
pull-request material examined for issue #113.

References:

- https://github.com/SRI-CSL/libpoly/issues/113
- https://github.com/SRI-CSL/libpoly/pull/25
- https://github.com/github/site-policy/blob/89e3584d46bab75dfab45a818796ab80e2d2c363/Policies/github-terms-of-service.md
  (effective April 2, 2020, section D.6)

## Copyright

LibPoly contains work by SRI and by other contributors. Existing copyright
notices in source files are kept, and the attributions they state still apply.
Some files, including Polyxx files, do not name their own copyright holders or
years. Git author information shows who recorded a contribution, not
necessarily who owns it, and is not treated here as evidence of employment or
copyright assignment.

This document does not attribute every file to SRI. It does not assign
copyright or claim that contributors assigned theirs, and it does not certify
that each contributor had the authority to license their work.

## Debian metadata

The old `debian/copyright` used the short name `GPL-3+` for `Files: *` and for
its license paragraph, although that paragraph's grant text says LGPL version 3
or later. Both labels are corrected to `LGPL-3+`. The paragraph now refers to
both the LGPL-3 and GPL-3 texts; the GPL-3 reference does not make
LGPL-covered code GPL-only.

## Third-party material

| Files | Origin and terms |
| --- | --- |
| `src/utils/u_memstream.c` and `.h` | Adapted from Mesa. MIT, copyright 2020 Lag Free Games, LLC. The existing source notices, including the VMware wording, are unchanged and reproduced in `licenses/MIT-u_memstream.txt`. |
| `src/utils/open_memstream.c` (implementation) | From Ian Piumarta's memstream 0.1, which its author states is MIT-licensed; see `licenses/memstream-NOTICE.txt`. LibPoly's adaptations are under the project license. |
| `test/polyxx/doctest.h` | doctest 2.4.10, MIT, copyright 2016–2021 Viktor Kirilov; upstream license in `licenses/MIT-doctest.txt`. The header also acknowledges code from Catch and lest under the Boost Software License 1.0, provided in `licenses/BSL-1.0.txt`. |

The doctest header's only difference from upstream 2.4.10 is a local PowerPC
debug-break branch; its MIT notice and Catch/lest acknowledgments are
unchanged. doctest is used only for tests and is not part of the library's
runtime.

GMP is an external build and link dependency. Its source is not bundled here,
and its own license and distribution terms apply separately. The table covers
the bundled components identified for this clarification; it does not certify
the authorship of every line of code.

## `open_memstream.c` comment correction

The older `open_memstream.c` began with an introductory comment in a manual
style. Full permission for that text has not been established, and the
implementation's origin and MIT designation do not by themselves settle it.

The correction replaces only that first comment with new text describing the
code. The code and conditional guards are unchanged: the fallback is still
compiled conditionally, its Windows branch is still a stub, and no
functionality or platform support is added.

The correction applies going forward. It does not rewrite the v0.2.1 tag or
other Git history, and it grants no retroactive permission for the removed
text. Anyone relying on the unchanged historical file should not read this
document as clearing all of its contents.

## Keeping the notices

When redistributing the source, keep `LICENCE`, this file, the relevant files
under `licenses/`, and the existing notices in source files. For binary or
combined-work distribution, check the applicable LGPL/GPL and third-party
conditions: copying these notices does not by itself meet every requirement,
such as source and relinking obligations. The build and install rules were not
changed for these files, so do not assume that `make install` installs them.
