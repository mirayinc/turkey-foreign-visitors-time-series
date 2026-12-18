## ----setup, include=FALSE-----------------------------------------------------
# Word çıktısında kod ve ham konsol çıktısı yer almaz; tablolar results = "asis" ile yazdırılır
knitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE, results = "hide",
                      fig.width = 8, fig.height = 3.6, fig.align = "center")
# Word çıktısında Türkçe karakterlerin bozulmaması için
if (.Platform$OS.type == "windows") {
  invisible(Sys.setlocale("LC_ALL", "Turkish"))
} else {
  invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))
}


## ----paketler-----------------------------------------------------------------
library(forecast)   # ts işlemleri, Acf/Pacf, ma, tslm, ets, Arima, auto.arima
library(lmtest)     # coeftest, dwtest


## ----yardimci-----------------------------------------------------------------
# ---------------- Yardımcı fonksiyonlar ----------------
# HKO = sqrt( hata kareler toplamı / (n - k) ), k = parametre sayısı
HKO <- function(hata, k) {
  hata <- as.numeric(hata)
  sqrt(sum(hata^2, na.rm = TRUE) / (sum(!is.na(hata)) - k))
}
# Sayıları Türkçe ondalık virgülle yazmak için
fmt   <- function(x, d = 3) trimws(format(round(x, d), decimal.mark = ",", nsmall = d))
fmt_p <- function(p) ifelse(p < 0.001, "< 0,001", fmt(p, 3))
# Metin içinde "p = 0,012" ya da "p < 0,001"
p_yaz <- function(p) ifelse(p < 0.001, "p < 0,001", paste0("p = ", fmt(p, 3)))
# Şekil ve tablo numaraları
S <- 0; T_no <- 0
sekil <- function(baslik) { S <<- S + 1; paste0("Şekil ", S, ". ", baslik) }
# Word tablosu (pipe table); sütun genişlikleri göreli olarak verilir
tablo_yaz <- function(df, basliklar, genislik, baslik, hiza = NULL) {
  T_no <<- T_no + 1
  if (is.null(hiza)) hiza <- rep("l", ncol(df))
  ayrac <- mapply(function(g, h) {
    d <- strrep("-", g)
    if (h == "c") paste0(":", substr(d, 2, g - 1), ":") else if (h == "r") paste0(substr(d, 1, g - 1), ":") else d
  }, genislik, hiza)
  satir <- function(x) paste0("| ", paste(x, collapse = " | "), " |")
  cat("\n", satir(basliklar), "\n", paste0("|", paste(ayrac, collapse = "|"), "|"), "\n", sep = "")
  for (i in seq_len(nrow(df))) cat(satir(as.character(unlist(df[i, ]))), "\n", sep = "")
  cat("\nTable: Tablo ", T_no, ". ", baslik, "\n\n", sep = "")
}
aylar <- c("Ocak", "Şubat", "Mart", "Nisan", "Mayıs", "Haziran",
           "Temmuz", "Ağustos", "Eylül", "Ekim", "Kasım", "Aralık")
# ACF / PACF: güven sınırı ve sınırı aşan gecikmeler
acf_asan <- function(x, lag.max = 42, kismi = FALSE) {
  x <- na.omit(as.numeric(x))
  r <- if (kismi) Pacf(x, lag.max = lag.max, plot = FALSE)$acf[, 1, 1]
       else Acf(x, lag.max = lag.max, plot = FALSE)$acf[-1, 1, 1]
  sinir <- 2 / sqrt(length(x))
  list(sinir = sinir, asan = which(abs(r) > sinir))
}
asan_metin <- function(a) {
  if (length(a$asan) == 0) "hiçbir gecikmede güven sınırları aşılmamaktadır"
  else if (length(a$asan) > 6)
    paste0(ifelse(1 %in% a$asan, "başta birinci gecikme olmak üzere ", ""), "çok sayıda gecikmede güven sınırları aşılmaktadır")
  else paste0(paste(a$asan, collapse = ", "), ifelse(length(a$asan) == 1, ". gecikmede", ". gecikmelerde"), " güven sınırları aşılmaktadır")
}
# Hata ACF yorumu: sınırı aşan ilişki sayısı ve birinci gecikme kontrolü
hata_acf_yorum <- function(e) {
  a <- acf_asan(e); p <- acf_asan(e, kismi = TRUE)
  karar <- if (length(a$asan) <= 2 && !(1 %in% a$asan))
    "Güven sınırlarını aşan ilişkilerin sayısı bir ikiyi geçmediği ve bunlar arasında birinci gecikme bulunmadığı için ACF grafiği hata serisinin akgürültü olduğu varsayımıyla çelişmemektedir."
  else if (1 %in% a$asan)
    "Birinci gecikmedeki ilişkinin güven sınırlarını aşması, hatalar arasında ilişki kaldığını göstermektedir."
  else
    "Güven sınırlarını aşan ilişkilerin sayısının bir ikiyi geçmesi, hatalar arasında ilişki kaldığını göstermektedir."
  paste0("Hata serisinin ACF grafiğinde (güven sınırı ±", fmt(a$sinir, 2), ") ", asan_metin(a),
         "; PACF grafiğinde ise ", asan_metin(p), ". ", karar)
}
# Box-Ljung testi: 1, 2, ..., 24. gecikmeler (fitdf > 0 ise serbestlik derecesi pozitif olsun diye k + 1'den başlar)
lb_hesap <- function(e, fitdf = 0) {
  e <- as.numeric(e)
  do.call(rbind, lapply((fitdf + 1):24, function(m) {
    b <- Box.test(e, lag = m, type = "Ljung", fitdf = fitdf)
    data.frame(Gecikme = m, Q = unname(b$statistic), sd = unname(b$parameter), p = b$p.value)
  }))
}
# Tabloda gösterilecek satırlar: hatalar akgürültüyse 24. gecikmeye kadar tümü, değilse ilk 3 gecikme
lb_goster <- function(lb) if (all(lb$p > 0.05)) lb else head(lb, 3)
lb_tablo <- function(e, baslik, fitdf = 0) {
  lb <- lb_hesap(e, fitdf)                       # karar 24 gecikmenin tümüne göre verilir
  g  <- lb_goster(lb)
  tablo_yaz(data.frame(g$Gecikme, fmt(g$Q, 2), g$sd, fmt_p(g$p)),
            c("Gecikme (k)", "Q değeri", "Serbestlik derecesi", "p değeri"),
            c(24, 24, 30, 24), baslik, rep("c", 4))
  invisible(lb)
}
lb_yorum <- function(lb) {
  if (all(lb$p > 0.05))
    paste0("Tablo ", T_no, " incelendiğinde, ", max(lb$Gecikme), ". gecikmeye kadar tüm gecikmelerde p > 0,05 olduğundan H₀ hipotezi (hatalar akgürültüdür) reddedilememektedir. Hata serisi akgürültü serisidir.")
  else {
    g <- lb_goster(lb); red <- g$Gecikme[g$p <= 0.05]
    paste0("Tablo ", T_no, " incelendiğinde, ", paste(red, collapse = ", "),
           ifelse(length(red) == 1, ". gecikmede", ". gecikmelerde"), " p < 0,05 olduğundan H₀ hipotezi (hatalar akgürültüdür) reddedilmektedir. Hata serisi akgürültü serisi değildir.")
  }
}
# Orijinal seri, tahmin serisi, alt ve üst sınırların birlikte grafiği
uyum_grafik <- function(seri, tahmin, alt, ust, baslik = "") {
  plot(seri, xlab = "Zaman", ylab = "Milyon kişi", col = 4, lwd = 2, main = baslik,
       ylim = range(c(seri, alt, ust), na.rm = TRUE))
  lines(tahmin, col = 2, lty = 2, lwd = 2)
  lines(alt, col = 3, lty = 3, lwd = 2)
  lines(ust, col = 6, lty = 3, lwd = 2)
  legend("topleft", c("Orijinal seri", "Tahmin serisi", "Alt sınır", "Üst sınır"),
         col = c(4, 2, 3, 6), lty = c(1, 2, 3, 3), lwd = 2, cex = 0.7, bg = "white")
}
# ACF ve PACF yan yana: her zaman 42 gecikme, eksen -1 ile 1 arası
acf_cift <- function(x, lag.max = 42) {
  par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
  Acf(x,  lag.max = lag.max, ylim = c(-1, 1), lwd = 3, main = "ACF", xlab = "Gecikme")
  Pacf(x, lag.max = lag.max, ylim = c(-1, 1), lwd = 3, main = "PACF", ylab = "PACF", xlab = "Gecikme")
  par(mfrow = c(1, 1))
}
# R'daki katsayı adlarını tablolarda okunur adlara çevirir
terim_ad <- function(x) {
  sozluk <- c("(Intercept)" = "Sabit", zaman = "t", trend = "t",
              sin1 = "sin(2πt/12)", cos1 = "cos(2πt/12)", sin2 = "sin(4πt/12)", cos2 = "cos(4πt/12)",
              s1 = "t·sin(2πt/12)", c1 = "t·cos(2πt/12)", s2 = "t·sin(4πt/12)", c2 = "t·cos(4πt/12)")
  alt <- c("₁", "₂", "₃", "₄", "₅")
  sapply(x, function(a) {
    if (a %in% names(sozluk)) return(sozluk[[a]])
    k <- as.integer(gsub("\\D", "", a))
    switch(gsub("\\d", "", a), ar = paste0("φ", alt[k]), ma = paste0("θ", alt[k]),
           sar = paste0("Φ", alt[k]), sma = paste0("Θ", alt[k]), a)
  }, USE.NAMES = FALSE)
}
reg_tablo <- function(model, baslik, adlar = NULL) {
  ct <- summary(model)$coefficients
  if (is.null(adlar)) adlar <- terim_ad(rownames(ct))
  tablo_yaz(data.frame(adlar, fmt(ct[, 1], 4), fmt(ct[, 2], 4), fmt(ct[, 3], 2), fmt_p(ct[, 4]),
                       ifelse(ct[, 4] < 0.05, "Önemli", "Önemsiz")),
            c("Terim", "Tahmin", "Std. hata", "t", "p değeri", "Sonuç"),
            c(24, 20, 20, 16, 20, 20), baslik, c("l", "r", "r", "r", "r", "l"))
}
ts_yap <- function(x) ts(x, start = c(2013, 1), frequency = 12)


## ----veri---------------------------------------------------------------------
veri <- read.csv("data/foreign_visitors_2013_2019.csv")
seri <- ts(veri$ziyaretci / 1e6, start = c(2013, 1), frequency = 12)
n <- length(seri)


## ----grafik, fig.cap=sekil("Türkiye'ye gelen aylık yabancı ziyaretçi sayısı (milyon kişi)")----
ts.plot(seri, xlab = "Zaman", ylab = "Milyon kişi", lwd = 2, col = 4)


## ----acf-orijinal, fig.cap=sekil("Orijinal serinin ACF ve PACF grafikleri")----
acf_cift(seri)
r0 <- Acf(seri, lag.max = 36, plot = FALSE)$acf[, 1, 1]


## ----d1, fig.cap=sekil("Birinci farkı alınmış serinin ACF ve PACF grafikleri")----
acf_cift(diff(seri))
r1 <- Acf(diff(seri), lag.max = 36, plot = FALSE)$acf[, 1, 1]


## ----d1D1, fig.cap=sekil("Birinci farkı ve mevsimsel farkı alınmış serinin ACF ve PACF grafikleri")----
S_ds <- S + 1   # fig.cap kod çalıştıktan sonra değerlendirildiği için +1; bu şeklin numarası (Box-Jenkins bölümünde atıf için)
ds <- diff(diff(seri), 12)
acf_cift(ds)
rd  <- Acf(ds,  lag.max = 12, plot = FALSE)$acf[, 1, 1]
rpd <- Pacf(ds, lag.max = 12, plot = FALSE)$acf[, 1, 1]


## ----ayr-top------------------------------------------------------------------
mho      <- ma(seri, order = 12, centre = TRUE)                 # 1) merkezsel hareketli ortalama (germe sayısı = 12)
mevsim   <- seri - mho                                          # 2) mevsim + hata
donemort <- t(matrix(data = mevsim, nrow = 12))                 # 3) yıllar x aylar
ort      <- colMeans(donemort, na.rm = TRUE)                    #    dönem ortalamaları
endeks   <- ort - mean(ort)                                     # 4) mevsimsel endeks (toplam = 0)
indeks    <- rep(endeks, length.out = n)                        # 5) endeksleri seri boyunca yaz
trenthata <- seri - indeks                                      # 6) trend + hata
trent     <- tslm(trenthata ~ trend)                            # 7) doğrusal trend
ay_tahmin <- ts_yap(indeks + trent$fitted.values)
ay_hata   <- seri - ay_tahmin
# Alt ve üst sınırlar: trend regresyonunun tahmin sınırları + mevsimsel endeks
tt       <- 1:n
ay_sinir <- predict(lm(as.numeric(trenthata) ~ tt), interval = "prediction", level = 0.95)
ay_alt   <- ts_yap(indeks + ay_sinir[, 2])
ay_ust   <- ts_yap(indeks + ay_sinir[, 3])
ct_tr    <- summary(trent)$coefficients


## ----ayr-top-tablo, results='asis'--------------------------------------------
tablo_yaz(data.frame(aylar, fmt(ort, 4), fmt(endeks, 4)),
          c("Ay", "Dönem ortalaması", "Mevsimsel endeks"), c(20, 30, 30),
          "Toplamsal ayrıştırma yöntemine ait mevsimsel endeksler (milyon kişi)", c("l", "r", "r"))


## ----ayr-top-trend, results='asis'--------------------------------------------
reg_tablo(trent, "Toplamsal ayrıştırma yönteminde trend bileşeni için kurulan regresyon modelinin parametre tahminleri",
          adlar = c("Sabit (a)", "t (b)"))


## ----ayr-top-grafik, fig.cap=sekil("Toplamsal ayrıştırma yöntemine ait orijinal seri, tahmin serisi, alt ve üst sınırlar")----
uyum_grafik(seri, ay_tahmin, ay_alt, ay_ust)


## ----ayr-top-hata, fig.cap=sekil("Toplamsal ayrıştırma yöntemine ait hata serisinin ACF ve PACF grafikleri")----
acf_cift(ay_hata)


## ----ayr-top-lb, results='asis'-----------------------------------------------
lb_ay <- lb_tablo(ay_hata, "Toplamsal ayrıştırma yöntemine ait hata serisinin Box-Ljung testi sonuçları")


## ----ayr-car------------------------------------------------------------------
mevsim1   <- seri / mho                                         # mevsim x hata
donemort1 <- t(matrix(data = mevsim1, nrow = 12))
ort1      <- colMeans(donemort1, na.rm = TRUE)
endeks1   <- ort1 / mean(ort1)                                  # mevsimsel endeks (ortalama = 1)
indeks1    <- rep(endeks1, length.out = n)
trenthata1 <- seri / indeks1                                    # trend x hata
trent1     <- tslm(trenthata1 ~ trend)
ayc_tahmin <- ts_yap(indeks1 * trent1$fitted.values)
ayc_hata   <- seri - ayc_tahmin
# Alt ve üst sınırlar: trend regresyonunun tahmin sınırları x mevsimsel endeks
ayc_sinir <- predict(lm(as.numeric(trenthata1) ~ tt), interval = "prediction", level = 0.95)
ayc_alt   <- ts_yap(indeks1 * ayc_sinir[, 2])
ayc_ust   <- ts_yap(indeks1 * ayc_sinir[, 3])
ct_tr1    <- summary(trent1)$coefficients


## ----ayr-car-tablo, results='asis'--------------------------------------------
tablo_yaz(data.frame(aylar, fmt(ort1, 4), fmt(endeks1, 4)),
          c("Ay", "Dönem ortalaması", "Mevsimsel endeks"), c(20, 30, 30),
          "Çarpımsal ayrıştırma yöntemine ait mevsimsel endeksler", c("l", "r", "r"))


## ----ayr-car-trend, results='asis'--------------------------------------------
reg_tablo(trent1, "Çarpımsal ayrıştırma yönteminde trend bileşeni için kurulan regresyon modelinin parametre tahminleri",
          adlar = c("Sabit (a)", "t (b)"))


## ----ayr-car-grafik, fig.cap=sekil("Çarpımsal ayrıştırma yöntemine ait orijinal seri, tahmin serisi, alt ve üst sınırlar")----
uyum_grafik(seri, ayc_tahmin, ayc_alt, ayc_ust)


## ----ayr-car-hata, fig.cap=sekil("Çarpımsal ayrıştırma yöntemine ait hata serisinin ACF ve PACF grafikleri")----
acf_cift(ayc_hata)


## ----ayr-car-lb, results='asis'-----------------------------------------------
lb_ayc <- lb_tablo(ayc_hata, "Çarpımsal ayrıştırma yöntemine ait hata serisinin Box-Ljung testi sonuçları")


## ----reg-top------------------------------------------------------------------
zaman <- 1:n   # "t" adı R'daki t() fonksiyonunu gölgelemesin diye "zaman" kullanılmıştır
y <- as.numeric(seri)
sin1 <- sin(2*pi*zaman/12);   cos1 <- cos(2*pi*zaman/12)
sin2 <- sin(2*pi*2*zaman/12); cos2 <- cos(2*pi*2*zaman/12)

reg1  <- lm(y ~ zaman + sin1 + cos1)                  # 1. harmonik
reg2  <- lm(y ~ zaman + sin1 + cos1 + sin2 + cos2)    # 2. harmonik
sinir1 <- predict(reg1, interval = "confidence", level = 0.95)
hata1  <- resid(reg1)
c1t <- summary(reg1)$coefficients


## ----reg1-tablo, results='asis'-----------------------------------------------
reg_tablo(reg1, "Toplamsal mevsimsel regresyon modelinin parametre tahminleri (birinci harmonik)")


## ----reg-top-grafik, fig.cap=sekil("Toplamsal mevsimsel regresyon modeline (birinci harmonik) ait orijinal seri, tahmin serisi, alt ve üst sınırlar")----
uyum_grafik(seri, ts_yap(fitted(reg1)), ts_yap(sinir1[, 2]), ts_yap(sinir1[, 3]))


## ----reg-top-hata, fig.cap=sekil("Toplamsal mevsimsel regresyon modeline ait hata serisinin ACF ve PACF grafikleri")----
acf_cift(hata1)


## ----reg-top-lb, results='asis'-----------------------------------------------
lb_r1 <- lb_tablo(hata1, "Toplamsal mevsimsel regresyon modeline (birinci harmonik) ait hata serisinin Box-Ljung testi sonuçları")


## ----reg2-tablo, results='asis'-----------------------------------------------
reg_tablo(reg2, "Toplamsal mevsimsel regresyon modelinin parametre tahminleri (ikinci harmonik)")


## ----reg-car------------------------------------------------------------------
s1 <- zaman*sin1; c1 <- zaman*cos1; s2 <- zaman*sin2; c2 <- zaman*cos2
reg3 <- lm(y ~ zaman + s1 + c1)                       # 1. harmonik
reg4 <- lm(y ~ zaman + s1 + c1 + s2 + c2)             # 2. harmonik
sinir3 <- predict(reg3, interval = "confidence", level = 0.95)
hata3  <- resid(reg3)
c3t <- summary(reg3)$coefficients


## ----reg3-tablo, results='asis'-----------------------------------------------
reg_tablo(reg3, "Çarpımsal mevsimsel regresyon modelinin parametre tahminleri (birinci harmonik)")


## ----reg-car-grafik, fig.cap=sekil("Çarpımsal mevsimsel regresyon modeline (birinci harmonik) ait orijinal seri, tahmin serisi, alt ve üst sınırlar")----
uyum_grafik(seri, ts_yap(fitted(reg3)), ts_yap(sinir3[, 2]), ts_yap(sinir3[, 3]))


## ----reg-car-hata, fig.cap=sekil("Çarpımsal mevsimsel regresyon modeline ait hata serisinin ACF ve PACF grafikleri")----
acf_cift(hata3)


## ----reg-car-lb, results='asis'-----------------------------------------------
lb_r3 <- lb_tablo(hata3, "Çarpımsal mevsimsel regresyon modeline (birinci harmonik) ait hata serisinin Box-Ljung testi sonuçları")


## ----reg4-tablo, results='asis'-----------------------------------------------
reg_tablo(reg4, "Çarpımsal mevsimsel regresyon modelinin parametre tahminleri (ikinci harmonik)")


## ----w-top--------------------------------------------------------------------
W_top <- ets(seri, model = "AAA", damped = FALSE)
# Not: R'daki alpha, beta, gamma sırasıyla metindeki α (düzey), γ (eğim), δ (mevsim) katsayılarıdır
sig_top <- sqrt(W_top$sigma2)
wt_alt  <- fitted(W_top) - qnorm(0.975) * sig_top
wt_ust  <- fitted(W_top) + qnorm(0.975) * sig_top


## ----w-top-tablo, results='asis'----------------------------------------------
tablo_yaz(data.frame(c("α (düzey)", "γ (eğim)", "δ (mevsim)", "L₀ (başlangıç düzeyi)", "b₀ (başlangıç eğimi)", "AIC"),
                     c(fmt(W_top$par[c("alpha", "beta", "gamma", "l", "b")], 4), fmt(W_top$aic, 2))),
          c("Parametre", "Değer"), c(40, 24), "Toplamsal Winters yöntemine ait parametre tahminleri", c("l", "r"))


## ----w-top-grafik, fig.cap=sekil("Toplamsal Winters yöntemine ait orijinal seri, tahmin serisi, alt ve üst sınırlar")----
uyum_grafik(seri, fitted(W_top), wt_alt, wt_ust)


## ----w-top-hata, fig.cap=sekil("Toplamsal Winters yöntemine ait hata serisinin ACF ve PACF grafikleri")----
acf_cift(residuals(W_top))


## ----w-top-lb, results='asis'-------------------------------------------------
lb_wt <- lb_tablo(residuals(W_top), "Toplamsal Winters yöntemine ait hata serisinin Box-Ljung testi sonuçları")


## ----w-car--------------------------------------------------------------------
W_car <- ets(seri, model = "MAM", damped = FALSE)
sig_car <- sqrt(W_car$sigma2)
# Çarpımsal hata: Z_t = tahmin * (1 + e_t)
wc_alt  <- fitted(W_car) * (1 - qnorm(0.975) * sig_car)
wc_ust  <- fitted(W_car) * (1 + qnorm(0.975) * sig_car)


## ----w-car-tablo, results='asis'----------------------------------------------
tablo_yaz(data.frame(c("α (düzey)", "γ (eğim)", "δ (mevsim)", "L₀ (başlangıç düzeyi)", "b₀ (başlangıç eğimi)", "AIC"),
                     c(fmt(W_car$par[c("alpha", "beta", "gamma", "l", "b")], 4), fmt(W_car$aic, 2))),
          c("Parametre", "Değer"), c(40, 24), "Çarpımsal Winters yöntemine ait parametre tahminleri", c("l", "r"))


## ----w-car-grafik, fig.cap=sekil("Çarpımsal Winters yöntemine ait orijinal seri, tahmin serisi, alt ve üst sınırlar")----
uyum_grafik(seri, fitted(W_car), wc_alt, wc_ust)


## ----w-car-hata, fig.cap=sekil("Çarpımsal Winters yöntemine ait hata serisinin ACF ve PACF grafikleri")----
acf_cift(residuals(W_car))


## ----w-car-lb, results='asis'-------------------------------------------------
lb_wc <- lb_tablo(residuals(W_car), "Çarpımsal Winters yöntemine ait hata serisinin Box-Ljung testi sonuçları")


## ----sarima-aday--------------------------------------------------------------
aday_tanim <- list(
  MA    = list(c(0,1,1, 0,1,0), c(0,1,1, 0,1,1), c(0,1,1, 1,1,0), c(0,1,2, 0,1,0)),
  AR    = list(c(1,1,0, 0,1,0), c(2,1,0, 0,1,0), c(3,1,0, 0,1,0), c(4,1,0, 0,1,0),
               c(1,1,0, 1,1,0), c(3,1,0, 0,1,1), c(3,1,0, 1,1,0)),
  Karma = list(c(1,1,1, 0,1,0), c(1,1,1, 0,1,1), c(2,1,1, 0,1,0), c(3,1,1, 0,1,0)))
dir.create("sekiller", showWarnings = FALSE)
model_adi <- function(o) paste0("ARIMA(", paste(o[1:3], collapse = ","), ")(", paste(o[4:6], collapse = ","), ")₁₂")
sarima <- list()
for (g in names(aday_tanim)) for (o in aday_tanim[[g]]) {
  m  <- Arima(seri, order = o[1:3], seasonal = o[4:6])
  ct <- coeftest(m); k <- length(coef(m))
  lb <- lb_hesap(residuals(m), fitdf = k)
  sarima[[model_adi(o)]] <- list(grup = g, model = m, ct = ct, k = k, lb = lb,
                                 onemli = all(ct[, 4] < 0.05), akgurultu = all(lb$p > 0.05))
}
# Uygun modeller (tüm katsayılar önemli ve hatalar akgürültü)
uygun <- names(sarima)[sapply(sarima, function(s) s$onemli && s$akgurultu)]
uygun_hko <- sapply(uygun, function(a) HKO(residuals(sarima[[a]]$model), sarima[[a]]$k))
uygun_bic <- sapply(uygun, function(a) sarima[[a]]$model$bic)
sec_ad <- names(which.min(uygun_bic))   # uygun modeller arasından BIC değeri en küçük olan seçilir
m_sec  <- sarima[[sec_ad]]$model


## ----sarima-blok-fonk---------------------------------------------------------
# Her aday model için parametre tablosu, Box-Ljung tablosu ve karar
sarima_blok <- function(a, no) {
  s <- sarima[[a]]
  cat("\n### ", no, " ", a, " Modeli\n\n", sep = "")
  tablo_yaz(data.frame(terim_ad(rownames(s$ct)), fmt(s$ct[, 1], 4), fmt(s$ct[, 2], 4), fmt(s$ct[, 3], 2),
                       fmt_p(s$ct[, 4]), ifelse(s$ct[, 4] < 0.05, "Önemli", "Önemsiz")),
            c("Katsayı", "Tahmin", "Std. hata", "z", "p değeri", "Sonuç"),
            c(20, 20, 20, 16, 20, 20), paste0(a, " modelinin parametre tahminleri"),
            c("l", "r", "r", "r", "r", "l"))
  cat("Tablo ", T_no, " incelendiğinde tüm katsayılara ait p değerleri 0,05'ten küçük olduğundan H₀ hipotezi reddedilmekte, ",
      "tüm katsayılar önemli bulunmaktadır (AIC = ", fmt(s$model$aic, 2), ", BIC = ", fmt(s$model$bic, 2), "). Modelin hata teriminin akgürültü olup olmadığı ACF ve PACF grafikleri ile Box-Ljung testi kullanılarak incelenmiştir.\n\n", sep = "")
  # Hata ACF/PACF grafiği: dosyaya çizilip Word'e şekil olarak eklenir
  dosya <- file.path("sekiller", paste0("arima_hata_", gsub("[^0-9]", "", a), ".png"))
  png(dosya, width = 8, height = 3.6, units = "in", res = 150)
  acf_cift(residuals(s$model)); dev.off()
  cat("![", sekil(paste0(a, " modeline ait hata serisinin ACF ve PACF grafikleri")), "](", dosya, "){width=6.5in}\n\n", sep = "")
  sarima[[a]]$sekil_no <<- S
  cat("Şekil ", S, " incelendiğinde; ", sub("^Hata serisinin ACF", "hata serisinin ACF", hata_acf_yorum(residuals(s$model))), "\n\n", sep = "")
  g <- lb_goster(s$lb)
  tablo_yaz(data.frame(g$Gecikme, fmt(g$Q, 2), g$sd, fmt_p(g$p)),
            c("Gecikme (k)", "Q değeri", "Serbestlik derecesi", "p değeri"), c(24, 24, 30, 24),
            paste0(a, " modeline ait hata serisinin Box-Ljung testi sonuçları"), rep("c", 4))
  cat(lb_yorum(s$lb), " Tüm katsayıları önemli ve hata serisi akgürültü olduğundan model uygundur.\n\n", sep = "")
}


## ----sarima-ozet, results='asis'----------------------------------------------
ozet <- do.call(rbind, lapply(names(sarima), function(a) {
  s <- sarima[[a]]
  onemsiz <- terim_ad(rownames(s$ct)[s$ct[, 4] >= 0.05])
  data.frame(s$grup, a, fmt(s$model$aic, 2), fmt(s$model$bic, 2),
             ifelse(length(onemsiz) == 0, "Yok", paste(onemsiz, collapse = ", ")),
             ifelse(s$onemli, ifelse(s$akgurultu, "Evet", "Hayır"), "–"),
             ifelse(s$onemli && s$akgurultu, fmt(HKO(residuals(s$model), s$k), 4), "–"),
             ifelse(s$onemli && s$akgurultu, "Uygun", "Uygun değil"))
}))
tablo_yaz(ozet, c("Grup", "Model", "AIC", "BIC", "Önemsiz katsayılar", "Hatalar akgürültü", "HKO", "Karar"),
          c(12, 34, 14, 14, 26, 22, 14, 20), "Denenen mevsimsel ARIMA modellerinin özeti (z testi ve Box-Ljung testi, α = 0,05)",
          c("l", "l", "r", "r", "l", "c", "r", "l"))
onemli_modeller <- names(sarima)[sapply(sarima, `[[`, "onemli")]
oto <- auto.arima(seri, ic = "bic")   # BIC ölçütüyle otomatik model seçimi (karşılaştırma için)


## ----sarima-detay, results='asis'---------------------------------------------
for (i in seq_along(uygun)) sarima_blok(uygun[i], paste0("6.2.", i))


## ----sarima-grafik, fig.cap=sekil(paste0(sec_ad, " modeline ait orijinal seri, tahmin serisi, alt ve üst sınırlar"))----
sig_s <- sqrt(m_sec$sigma2)
s_alt <- fitted(m_sec) - qnorm(0.975) * sig_s
s_ust <- fitted(m_sec) + qnorm(0.975) * sig_s
uyum_grafik(seri, fitted(m_sec), s_alt, s_ust)


## ----karsilastirma, results='asis'--------------------------------------------
# k: tahmin edilen parametre sayısı
#  - ayrıştırma: 2 trend katsayısı + 11 serbest mevsimsel endeks = 13
#  - Winters: 3 düzleştirme katsayısı + 13 başlangıç değeri = 16
# HKO gözlem - tahmin farkıyla (Winters için "response" hatalar) hesaplanır
yontemler <- list(
  list("Ayrıştırma – Toplamsal",           ay_hata,          ay_hata,                              13, 0),
  list("Ayrıştırma – Çarpımsal",           ayc_hata,         ayc_hata,                             13, 0),
  list("Regresyon – Toplamsal (1. harmonik)", hata1,         hata1,                                4,  0),
  list("Regresyon – Çarpımsal (1. harmonik)", hata3,         hata3,                                4,  0),
  list("Winters – Toplamsal",              residuals(W_top), residuals(W_top, type = "response"),  length(W_top$par), 0),
  list("Winters – Çarpımsal",              residuals(W_car), residuals(W_car, type = "response"),  length(W_car$par), 0))
for (a in uygun) yontemler[[length(yontemler) + 1]] <-
  list(paste0("Box-Jenkins – ", a), residuals(sarima[[a]]$model), residuals(sarima[[a]]$model), sarima[[a]]$k, sarima[[a]]$k)
kars <- do.call(rbind, lapply(yontemler, function(m) {
  lb <- lb_hesap(m[[2]], fitdf = m[[5]])
  data.frame(Yontem = m[[1]], k = m[[4]], HKO_say = HKO(m[[3]], m[[4]]),
             pmin = min(lb$p), Gecerli = all(lb$p > 0.05))
}))
kars <- kars[order(!kars$Gecerli, kars$HKO_say), ]
en_iyi <- kars$Yontem[1]
en_iyi_ad <- if (grepl("^Winters", en_iyi)) paste(tolower(sub("Winters – ", "", en_iyi)), "Winters") else en_iyi
kars$Sonuc <- ifelse(kars$Gecerli, "Geçerli", "Geçerli değil")
kars$Sonuc[1] <- "Geçerli – seçildi"
tablo_yaz(data.frame(kars$Yontem, kars$k, ifelse(kars$Gecerli, fmt(kars$HKO_say, 4), "–"), fmt_p(kars$pmin), kars$Sonuc),
          c("Yöntem", "k", "HKO", "En küçük Box-Ljung p değeri", "Sonuç"),
          c(50, 10, 18, 30, 28),
          "Yöntemlerin karşılaştırılması (k: parametre sayısı; Box-Ljung testi 24. gecikmeye kadar)",
          c("l", "c", "r", "r", "l"))


## ----ongoru-------------------------------------------------------------------
ongoru   <- forecast(W_car, h = 12)
ongoru_s <- forecast(m_sec, h = 12)


## ----ongoru-tablo, results='asis'---------------------------------------------
karsi <- data.frame(Ay = paste(aylar, 2020),
                    Ongoru = fmt(ongoru$mean, 3),
                    Alt80 = fmt(ongoru$lower[, 1], 3), Ust80 = fmt(ongoru$upper[, 1], 3),
                    Alt95 = fmt(ongoru$lower[, 2], 3), Ust95 = fmt(ongoru$upper[, 2], 3),
                    SARIMA = fmt(ongoru_s$mean, 3))
tablo_yaz(karsi, c("Ay", "Öngörü (Winters)", "%80 alt", "%80 üst", "%95 alt", "%95 üst", "ARIMA öngörüsü"),
          c(34, 26, 20, 20, 20, 20, 28),
          "Çarpımsal Winters yöntemiyle 2020 öngörüleri ve öngörü aralıkları (milyon kişi)",
          c("l", rep("r", 6)))


## ----uyum-grafigi, fig.height=4.8, fig.cap=sekil("Çarpımsal Winters yöntemine ait orijinal seri, tahmin serisi, alt ve üst sınırlar ile 2020 öngörüleri")----
plot(seri, xlim = c(2013, 2021), ylim = c(0, 9.5), col = 4, lwd = 2,
     xlab = "Zaman", ylab = "Milyon kişi")
zaman_f <- as.numeric(time(ongoru$mean))
polygon(c(zaman_f, rev(zaman_f)), c(ongoru$lower[, 2], rev(ongoru$upper[, 2])),
        col = adjustcolor("orange", 0.25), border = NA)
polygon(c(zaman_f, rev(zaman_f)), c(ongoru$lower[, 1], rev(ongoru$upper[, 1])),
        col = adjustcolor("orange", 0.45), border = NA)
lines(wc_alt, col = 3, lty = 3, lwd = 1.5)
lines(wc_ust, col = 6, lty = 3, lwd = 1.5)
lines(ongoru$lower[, 2], col = 3, lty = 3, lwd = 1.5)
lines(ongoru$upper[, 2], col = 6, lty = 3, lwd = 1.5)
lines(fitted(W_car), col = 2, lty = 2, lwd = 2)
lines(ongoru$mean, col = 2, lwd = 2)
lines(seri, col = 4, lwd = 2)
abline(v = 2020, lty = 3, col = "grey30")
legend("topleft", c("Orijinal seri", "Tahmin serisi", "2020 öngörüsü", "Alt sınır (%95)",
                    "Üst sınır (%95)", "%80 öngörü aralığı", "%95 öngörü aralığı"),
       col = c(4, 2, 2, 3, 6, adjustcolor("orange", 0.45), adjustcolor("orange", 0.25)),
       lty = c(1, 2, 1, 3, 3, NA, NA), lwd = c(2, 2, 2, 1.5, 1.5, NA, NA),
       pch = c(NA, NA, NA, NA, NA, 15, 15), pt.cex = 2, cex = 0.7, bg = "white")

