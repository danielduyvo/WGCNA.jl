# Notice

WGCNA.jl is a translation to Julia, with changes, of the R package WGCNA and of parts of the packages it uses.

    Copyright (C) 2026 WGCNA.jl contributors

This program is free software; you can redistribute it and/or modify it under the terms of version 2 of the GNU General
Public License as published by the Free Software Foundation. It comes without any warranty. The full text is in
[LICENSE](LICENSE). SPDX identifier: `GPL-2.0-only`.

Version 2 only, because `impute` is offered under that version alone. Parts taken from works with other terms are listed
below; those works remain available from their authors under their own terms.

All files were translated and changed in 2026. The Git history has the dates of each change, and
[docs/upstream_bugs.md](docs/upstream_bugs.md) lists where results differ from the originals on purpose. The original
authors did not take part in this translation and are not responsible for its errors.

## Original works

| Work | Authors and copyright | License | Used in |
| --- | --- | --- | --- |
| WGCNA 1.74 | Peter Langfelder, Steve Horvath, Chaochao Cai, Jun Dong, Jeremy Miller, Lin Song, Andy Yip, Bin Zhang. Copyright (C) 2008 Peter Langfelder; parts based on R by the R Development team | GPL (>= 2) | most of `src/`, `ext/`, `data/genelists/`, `test/` |
| qvalue, as modified in WGCNA | John D. Storey, Peter Langfelder | GPL (>= 2), as part of WGCNA | `src/qvalue.jl` |
| Statistics for Microarray Analysis, as included in WGCNA | Sandrine Dudoit, Yee Hwa (Jean) Yang, Jane Fridlyand | GPL (>= 2), as part of WGCNA | `src/plots.jl`, `src/rgcolors.jl` |
| dynamicTreeCut 1.63-1 | Peter Langfelder, Bin Zhang, with contributions from Steve Horvath | GPL (>= 2) | `src/treecut.jl` |
| fastcluster 1.3.0 | Copyright (c) 2011 Daniel Müllner; from version 1.1.24 on, (c) Google Inc. | BSD 2-clause (chosen here) or GPL-2 | `src/hclust.jl`, which has the full license text |
| impute 1.76.0 | Trevor Hastie, Robert Tibshirani, Balasubramanian Narasimhan, Gilbert Chu | GPL-2 | `src/imputeknn.jl` |
| preprocessCore 1.64.0 | Copyright (C) 2002-2021 Ben Bolstad | LGPL (>= 2) | `src/normquantiles.jl` |
| survival 3.5-7 | Terry M. Therneau, Thomas Lumley, Elizabeth Atkinson, Cynthia Crowson. Copyright 2000 Mayo Foundation for Medical Education and Research. This software is accepted by users "as is" and without warranties or guarantees of any kind. | LGPL (>= 2) | `src/coxph.jl` |
| R 4.3 | Copyright (C) 1995-2023 The R Core Team; (C) 2002-2023 The R Foundation; (C) 1995, 1996 Robert Gentleman and Ross Ihaka | GPL-2 or GPL-3 | `src/smoothspline.jl`, `src/rrandom.jl`, `src/pretty.jl`, `src/graphics.jl`, `src/rnumeric.jl`, `data/rcolors.tsv` |
| Mersenne Twister, as included in R | Copyright (C) 1997, 1999 Makoto Matsumoto and Takuji Nishimura | as part of R | `src/rrandom.jl` |

`src/mutualinfo.jl` gives the results of the R packages `infotheo`, `minet` and `entropy`, and `src/clustercomparison.jl`
those of a function of `Hmisc`. They are written from published formulas and the packages' behaviour and contain none of
their code.

## Adobe font metrics

`data/helvetica.tsv` holds character sizes from Adobe's metrics of Helvetica and Helvetica-Bold. It was changed: only the
widths and heights of characters were kept, in another format.

Copyright (c) 1985, 1987, 1989, 1990, 1993, 1997 Adobe Systems Incorporated. All Rights Reserved.

> This file and the 14 PostScript(R) AFM files it accompanies may be used, copied, and distributed for any purpose and
> without charge, with or without modification, provided that all copyright notices are retained; that the AFM files are
> not distributed without this file; that all modifications to this file or any of the AFM files are prominently noted in
> the modified file(s); and that this paragraph is not modified. Adobe Systems has no responsibility or obligation to
> support the use of the AFM files.
