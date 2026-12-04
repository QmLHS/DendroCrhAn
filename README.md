# Climate response of tree radial growth to drought stress in Europe: a multi-site approach

Official repository for the paper *"Climate response of tree radial growth to drought stress in Europe: a multi-site approach"*.
It contains the custom R package and reproducible R Markdown scripts used for the dendroclimatic analysis presented in the manuscript.

## Repository Contents

- **R Package (`DESCRIPTION`, `NAMESPACE`, `.Rbuildignore`, `R/`, `man/`)**: Contains the core *`DendroCrhAn`* R package, providing functions and tools to reproduce the main analytical workflow described in the paper (*See below for the package installation*).
- **`code/Pipeline.Rmd`**: Contains the full analysis in R Markdown format (*See below for external data requirements*).
- **`paper/`**: Contains the manuscript files.

### Files
* `code/specie_tassonomia.csv`: Lookup table mapping species codes to full taxonomic names.
* `code/rat.rds`: The climate zone lookup table.
---

## External Data Requirements

Due to file size and licensing, raw climatic and spatial datasets are not hosted directly in this repository. To run the R Markdown script, please obtain the following files and place them in the `DendroCrhAn\Dati` folder:

1. **Tree-ring width data (Stand files):**
   * Automatically downloaded using the dedicated script included in the code, or manually available at: `https://www.ncei.noaa.gov/pub/data/paleo/treering/measurements/europe/`.

2. **SPEI (`spei01.nc`):**
   * Available from the Global SPEI database at: `https://spei.csic.es/index.html`.

3. **Potential Evapotranspiration (`CRU_TS_pet.nc`):**
   * Available from the CEDA Archive, inside the file `cru_ts4.08.1901.2023.pet.dat.nc.gz` at: `https://data.ceda.ac.uk/badc/cru/data/cru_ts/cru_ts_4.08/data/pet`.

4. **Köppen-Geiger Climate Classification (`KG_1986-2010.gri`, `KG_1986-2010.grd`, and `rat.rds`):**
   * The raster files (`KG_1986-2010`) and the associated climate zone lookup table (`rat.rds`) are available from `Map_KG-Global.zip` at: `https://koeppen-geiger.vu-wien.ac.at/present.htm`.
   *(Note: `rat.rds` is a small file inside the .RData from Map_KG-Global.zip).*

---

## Installation

You can install the development version of **DendroCrhAn** directly from GitHub using:

```R
# install.packages("remotes")
remotes::install_github("QmLHS/DendroCrhAn")
```
