[DOI](https://doi.org/10.5281/zenodo.19845170)

This repository serves as an archive for the procedures and scripts used for generation and formatting of the data libraries used by the  [DCHAIN-PHITS](https://doi.org/10.1016/j.nimb.2020.10.005) activation and decay code coupled to and distributed with the [PHITS general purpose Monte Carlo particle transport code](https://phits.jaea.go.jp/).



The PDF document outlines the procedures employed in updating the nuclear data libraries used by DCHAIN. This document is an excerpt of my internal notes documentation I had composed while working on DCHAIN's development/modernization on the PHITS team. I am no longer employed on the PHITS team, but I have been given approval from Tastuhiko Sato leading the PHITS team to publish this document and its scripts.

While these were not originally intended to be published, these notes and scripts (found in the `codes` directory) appear to be of interest to the PHITS community; therefore, I am sharing them now (April 2026). This document and the accompanying Python scripts are presented as-is. This work was conducted on a Windows 10 PC using contemporary Python versions of the time (namely, versions 3.7 to 3.9).  While some of these scripts have been used since for a few one-off library updates, some have remained untouched since late 2019. These procedures and scripts are no longer actively maintained (at least not by this author) and are presented here more for the purposes of preservation of knowledge and utility to those engaging in similar efforts in the future.

Do note that while the data generation/formatting procedures remain true that some of the additional information here is outdated. This document was largely composed toward the beginning of much of my work on DCHAIN, before I had implemented a variety of additional features, such as being able to specify a data library file name in the DCHAIN input.  So, keep in mind that anything presented in the PHITS manual, DCHAIN manual, or any lecture materials that conflict with this document are newer than the contents of this document and should supersede it.
