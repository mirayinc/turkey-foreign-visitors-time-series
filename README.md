# Foreign Visitors to Turkey: Time Series Analysis

Time series analysis of monthly foreign visitor arrivals to Turkey (January 2013 – December 2019, 84 observations) in R, with a forecast for 2020. Decomposition, seasonal regression, Holt-Winters and seasonal ARIMA models are fitted, checked for white-noise residuals and compared.

This was my term project for the İST489 Time Series Analysis course. The report and the code comments are in Turkish.

📄 **[Read the full report (PDF, Turkish)](report/report.pdf)**

![Monthly foreign visitors to Turkey, in millions](figures/series.png)

## Approach

1. **Exploration:** time plot, ACF and PACF. The series has a trend and a 12-month seasonal pattern whose amplitude grows with the level. It becomes stationary after one regular and one seasonal difference (d = 1, D = 1).
2. **Modeling:** additive and multiplicative versions of decomposition, harmonic regression and Holt-Winters, plus 15 candidate seasonal ARIMA models.
3. **Validation:** a method counts as valid only if its residuals are white noise (Ljung-Box test up to lag 24, α = 0.05). ARIMA models must also have all coefficients significant.
4. **Selection:** valid methods are compared by the root mean squared error adjusted for the number of estimated parameters, k: √(Σe² / (n − k)).

## Results

| Method | k | RMSE (millions) | Smallest Ljung-Box p | Valid |
| --- | :-: | --: | --: | :-: |
| **Holt-Winters, multiplicative** | 16 | **0.2323** | 0.249 | ✓ selected |
| ARIMA(3,1,0)(0,1,0)₁₂ | 3 | 0.2377 | 0.215 | ✓ |
| ARIMA(0,1,2)(0,1,0)₁₂ | 2 | 0.2398 | 0.152 | ✓ |
| Holt-Winters, additive | 16 | 0.2752 | 0.058 | ✓ |
| Decomposition (additive, multiplicative) | 13 | – | < 0.001 | ✗ |
| Harmonic regression (additive, multiplicative) | 4 | – | < 0.001 | ✗ |

Decomposition and regression assume one fixed trend, so they cannot follow the 2016 drop and the recovery after it.

### 2020 forecast

![Multiplicative Holt-Winters fit and 2020 forecast](figures/forecast_2020.png)

The selected model puts the 2020 peak in July at 6.92 million visitors (95% interval: 4.82–9.02) and the low in January at 1.70 million (1.47–1.93).

**Limitations:** errors are in-sample, with no separate test period. The forecast assumes the 2013–2019 pattern continues, so it does not reflect the effect of COVID-19 on 2020.

## Files

| File | Contents |
| --- | --- |
| [`analysis.R`](analysis.R) | All analysis code |
| [`report.Rmd`](report.Rmd) | R Markdown source of the report |
| [`report/report.pdf`](report/report.pdf) | Final report |
| [`data/foreign_visitors_2013_2019.csv`](data/foreign_visitors_2013_2019.csv) | Monthly data: `tarih` (year-month), `ziyaretci` (number of visitors) |
| [`figures/`](figures) | Figures used in this README |

## How to run

Run from the repository root. Tested with R 4.3.3.

```r
install.packages(c("forecast", "lmtest", "rmarkdown"))

source("analysis.R")                                # run the analysis
rmarkdown::render("report.Rmd", "word_document")    # build the report (needs Pandoc, included with RStudio)
```

## Data source

Border entry and exit statistics of the [Republic of Türkiye Ministry of Culture and Tourism](https://yigm.ktb.gov.tr/TR-9854/sinir-giris-cikis-istatistikleri.html), compiled from monthly tables. The full reference list is in the report.

## License

The code is available under the [MIT License](LICENSE).
