### Thomasomys distribution in northern Andes ###
#SDM
library(readr)
library(raster)
library(sf)
library(usdm)
library(sdm)
library(ecospat)
xy <- read.csv("Thomasomys_species.csv")
bios <- stack(list.files(path = "D:/Desktop/Thomasomys/SDM//Bios", pattern = "tif", full.names = T))
plot(bios$bio_4)
bios_df <- as.data.frame(bios)
v1 <- vifcor(bios_df, th = 0.7)
bios.red <- exclude(bios, v1)
v1
abs_obs <- 500
pseudo_abs_train <- ecospat.rand.pseudoabsences(nbabsences=abs_obs[1],
                                                glob=bios.all,colxyglob=1:2, colvar=1:2, presence=presences,
                                                colxypresence=1:2, mindist=0.04166667)
DataSpecies <- SpatialPointsDataFrame(coords = xy, data = DataSpeciesTrain.spp,
                                      proj4string = CRS("+proj=longlat +datum=WGS84 +ellps=WGS84 +towgs84=0,0,0"))
DataSpecies <- DataSpecies[,c(-1,-2)]

d1 <- sdmData(formula=Rep1~., train=DataSpecies, predictors=v1)
m1 <- sdm(Rep1~, data=d1, methods= c("glm", "maxent"), test.percent=30, n=10)
m1
bios_ps <- stack(list.files(path = "D:/Desktop/Thomasomys/SDM//Bios", pattern = "tif", full.names = T))
names(bios_ps) <- names(bios)
plot(bios_ps[[2]])
e2a <- ensemble(m1,newdata=bios_ps,filename='ps.tif', setting=list(method='weighted',stat='TSS'))
#Binary threshold of 0.9 occurrences
mpa.e1 <- ecospat.mpa(Model, Coordinates, perc = .9)
mpa.e1
bin.e1 <- ecospat.binary.model(Model, mpa.e1)
library(letsR)
PAM <- lets.presab(
  bin.e1,
  xmn = -82, xmx = -75,
  ymn = -7,  ymx = 3,
  resol = 0.1,
  show.matrix = TRUE,
  crs = CRS("+proj=longlat +datum=WGS84"),
  cover = 0
)
PAM
#PD
Phy <- read.nexus("Phy_Thomasomys")
pd <- pd(PAM, Phy, include.root = TRUE)
head(pd)
modelPD <- lm(PD ~ SR, data = pd)
summary(modelPD)
str(modelPD)
pd_res$resPD <- residuals(modelPD)
head(pd_res)
#Distribution centroids
library(raster)
library(sp)
library(sf)
species_df <- read.csv("Thomasomys_species.csv", stringsAsFactors = FALSE)

crs_utm <- CRS("+proj=utm +zone=17 +datum=WGS84 +units=m +no_defs")

calc_centroid_shift <- function(species_name) {
  
  past_file    <- paste0("Past/", species_name, "_ps.tif")
  present_file <- paste0("Present/", species_name, "_p.tif")
  
  if (!file.exists(past_file) | !file.exists(present_file)) {
    return(NULL)
  }
  
  sdm_past    <- raster(past_file)
  sdm_present <- raster(present_file)
  
  sdm_past_utm <- projectRaster(sdm_past, crs = crs_utm, method = "ngb")
  sdm_pres_utm <- projectRaster(sdm_present, crs = crs_utm, method = "ngb")
  
  coords_past <- xyFromCell(
    sdm_past_utm,
    which(values(sdm_past_utm) == 1)
  )
  
  coords_pres <- xyFromCell(
    sdm_pres_utm,
    which(values(sdm_pres_utm) == 1)
  )
  
  if (nrow(coords_past) == 0 | nrow(coords_pres) == 0) {
    return(NULL)
  }
  
  centroid_past <- colMeans(coords_past)
  centroid_pres <- colMeans(coords_pres)
  
  dx <- centroid_pres[1] - centroid_past[1]
  dy <- centroid_pres[2] - centroid_past[2]
  
  distance_km <- sqrt(dx^2 + dy^2) / 1000
  angle_deg   <- (atan2(dy, dx) * 180 / pi) %% 360
  
  data.frame(
    species = species_name,
    x_past = centroid_past[1],
    y_past = centroid_past[2],
    x_present = centroid_pres[1],
    y_present = centroid_pres[2],
    distance_km = distance_km,
    angle_deg = angle_deg
  )
}

results <- bind_rows(
  lapply(species_df$species, calc_centroid_shift)
)

####Phylo analysis 
set.seed(1)
FLAG <- c("Thomasomys_baeops", "Thomasomys_ucucha")
to_tip <- function(x) gsub(" ", "_", sub("sp\\. ", "sp_", x))

d <- read_excel("data.xlsx")
names(d) <- c("sp","grp","age","per","dist","dir","net","pct")
d <- d %>% mutate(tip = to_tip(sp),
                  ang = as.numeric(sub("^\\s*(-?[0-9.]+).*$", "\\1", dir)) %% 360,
                  p   = recode(per, "LI - EH" = "LIEH", "EH - Present" = "EHP", "LI - Present" = "LIP"))

area <- d %>% select(tip, p, net, pct) %>%
  pivot_wider(names_from = p, values_from = c(net, pct)) %>%
  mutate(A_LI = case_when(pct_LIP  < 100 ~ abs(net_LIP)  / (pct_LIP  / 100),
                          pct_LIEH < 100 ~ abs(net_LIEH) / (pct_LIEH / 100),
                          TRUE           ~ abs(net_EHP)  / (pct_EHP  / 100) - net_LIEH),
         A_EH = A_LI + net_LIEH, A_P = A_LI + net_LIP)

w <- d %>% select(tip, grp, p, dist, ang) %>%
  pivot_wider(names_from = p, values_from = c(dist, ang)) %>%
  left_join(area %>% select(tip, A_LI, A_EH, A_P), by = "tip") %>%
  mutate(lrEHP = log2(A_P / A_EH), lrLIP = log2(A_P / A_LI),
         Este  = dist_EHP * sin(ang_EHP * pi / 180),
         Norte = dist_EHP * cos(ang_EHP * pi / 180),
         fiable = !tip %in% FLAG)

tf <- "thomasomys_final.trees"
trF <- tryCatch(read.nexus(tf), error = function(e) treeio::read.beast(tf)@phylo)
trF <- drop.tip(trF, c("Oligoryzomys_chacoensis", "Rhipidomys_macrurus", "Sigmodon_hispidus"))
stopifnot(Ntip(trF) == 70)

DR <- function(tree) {
  n <- Ntip(tree); out <- setNames(numeric(n), tree$tip.label)
  for (i in 1:n) {
    e <- which(tree$edge[, 2] == i); s <- 0; j <- 1
    repeat { s <- s + tree$edge.length[e] * 0.5^(j - 1)
             e <- which(tree$edge[, 2] == tree$edge[e, 1]); if (!length(e)) break; j <- j + 1 }
    out[i] <- 1 / s }
  out }
drF <- DR(trF)

info <- read_excel("Tabla_S_DR_Thomasomys.xlsx", sheet = "DR_por_especie") %>%
  transmute(tip = `Nombre en árbol`, grupo = Grupo, EC = `Ecuador (EC)` == "Sí")
full <- data.frame(tip = names(drF), DR = drF) %>% left_join(info, by = "tip")

tab_grupos <- full %>% group_by(grupo) %>%
  summarise(n = n(), n_EC = sum(EC), mediana = median(DR), media = mean(DR),
            min = min(DR), max = max(DR)) %>% arrange(desc(media))
kw <- kruskal.test(DR ~ grupo, data = full)
mw <- wilcox.test(DR ~ EC, data = full)

x  <- setNames(factor(as.integer(full$EC)), full$tip)[trF$tip.label]
fk <- fitMk(trF, x, model = "ER"); q <- fk$rates
Q  <- matrix(c(-q, q, q, -q), 2, dimnames = list(c("0","1"), c("0","1")))
dif <- function(s) mean(drF[s == "1"]) - mean(drF[s == "0"])
d_obs <- dif(x); nEC <- sum(x == "1"); nul <- c()
while (length(nul) < 5000) {
  s <- sim.Mk(trF, Q, nsim = 500)
  for (k in seq_along(s)) if (abs(sum(s[[k]] == "1") - nEC) <= 7) nul <- c(nul, dif(s[[k]][trF$tip.label]))
}
p_fisse <- mean(abs(nul[1:5000]) >= abs(d_obs))
                
tr15 <- keep.tip(trF, w$tip)
w$DR <- drF[w$tip]
w$DR_podado <- DR(tr15)[w$tip]                  
cor_podado <- cor(w$DR, w$DR_podado, method = "spearman")

essim <- function(tree, dat, var, nsim = 9999) {  
  y <- setNames(dat[[var]], dat$tip)[tree$tip.label]
  l <- log(setNames(dat$DR, dat$tip)[tree$tip.label])
  r <- cor(l, y); sims <- fastBM(tree, nsim = nsim)
  rs <- apply(sims, 2, function(z) cor(l, z[tree$tip.label]))
  c(r = r, p = mean(abs(rs) >= abs(r)))
}
w <- w %>% mutate(ldEHP = log(dist_EHP), ldLIP = log(dist_LIP))
vars <- c(ldEHP = "Distance EH→P (log)", ldLIP = "Distance LI→P (log)",
          lrEHP = "Δ range EH→P (log2)", lrLIP = "Δ range LI→P (log2)", Este = "Eastward component EH→P")
w13 <- w[w$fiable, ]; tr13 <- keep.tip(tr15, w13$tip)
tab_essim <- do.call(rbind, lapply(names(vars), function(v) {
  a <- essim(tr15, w, v); b <- essim(tr13, w13, v)
  data.frame(variable = vars[v], r = a["r"], p = a["p"], r_sin = b["r"], p_sin = b["p"])
}))
mcirc <- function(a, wt = NULL) { t <- a * pi / 180; if (is.null(wt)) wt <- rep(1, length(t))
  C <- sum(wt * cos(t)) / sum(wt); S <- sum(wt * sin(t)) / sum(wt)
  c(theta = (atan2(S, C) * 180 / pi) %% 360, R = sqrt(C^2 + S^2)) }
rayleigh_p <- function(a) { n <- length(a); Rn <- n * mcirc(a)["R"]
  unname(min(1, exp(sqrt(1 + 4 * n + 4 * (n^2 - Rn^2)) - (1 + 2 * n)))) }  
ic_boot <- function(a, B = 5000) { m <- mcirc(a)["theta"]
  b <- replicate(B, mcirc(sample(a, replace = TRUE))["theta"])
  unname(m + quantile(((b - m + 180) %% 360) - 180, c(.025, .975))) }
etq <- c(LIEH = "LI → EH", EHP = "EH → Present", LIP = "LI → Present")

tab_circ <- do.call(rbind, lapply(names(etq), function(k) {
  a <- w[[paste0("ang_", k)]]; m <- mcirc(a); p <- rayleigh_p(a)
  ci <- if (p < .05) { ib <- ic_boot(a); sprintf("%.0f–%.0f", ib[1] %% 360, ib[2] %% 360) } else "—"
  mw_ <- mcirc(a, w[[paste0("dist_", k)]]); ax <- mcirc(2 * a)
  a2 <- a[w$fiable]; m2 <- mcirc(a2)
  data.frame(intervalo = etq[k], theta = m["theta"], R = m["R"], p_Rayleigh = p, IC95 = ci,
             theta_pond = mw_["theta"], R_pond = mw_["R"], R_axial = ax["R"], p_axial = rayleigh_p(2 * a),
             theta_sin = m2["theta"], R_sin = m2["R"], p_sin = rayleigh_p(a2))
}))
wil   <- wilcox.test(w$dist_LIEH, w$dist_EHP, paired = TRUE)
wil13 <- wilcox.test(w13$dist_LIEH, w13$dist_EHP, paired = TRUE)

angdif <- function(a) { D <- abs(outer(a, a, "-")) %% 360; pmin(D, 360 - D) }
P <- cophenetic(tr15)[w$tip, w$tip]
tab_mantel <- do.call(rbind, lapply(names(etq), function(k) {
  D <- angdif(w[[paste0("ang_", k)]]); dimnames(D) <- dimnames(P)
  mt <- mantel.test(P, D, nperm = 9999, alternative = "greater")
  data.frame(intervalo = etq[k], r = cor(P[lower.tri(P)], D[lower.tri(D)]), p = mt$p)
}))
pgls1 <- function(v) {
  m <- tryCatch(gls(as.formula(paste(v, "~ 1")), data = w, method = "ML",
                    correlation = corPagel(0.5, tr15, form = ~tip)),
                error = function(e) gls(as.formula(paste(v, "~ 1")), data = w, method = "ML",
                    correlation = corPagel(0, tr15, form = ~tip, fixed = TRUE)))
  tt <- summary(m)$tTable
  data.frame(variable = v, media_km = tt[1, 1], p = tt[1, 4],
             lambda = coef(m$modelStruct$corStruct, unconstrained = FALSE))
}
tab_pgls <- rbind(pgls1("Este"), pgls1("Norte"))
wb <- createWorkbook()
add <- function(nm, df) { addWorksheet(wb, nm); writeData(wb, nm, df) }
add("1a_DR_groups", tab_grupos)
add("1b_DR_tests", data.frame(
  prueba = c("Kruskal–Wallis groups", "Mann–Whitney EC vs non-EC", "FiSSE-like EC vs non-EC"),
  estadistico = c(kw$statistic, mw$statistic, d_obs), p = c(kw$p.value, mw$p.value, p_fisse)))
add("1c_DR_15spp", w %>% select(tip, grp, DR, DR_podado))
add("1d_ESsim", tab_essim)
add("2a_circular", tab_circ)
add("2b_Wilcoxon_Mantel_PGLS", rbind(
  data.frame(prueba = "Paired Wilcoxon (15 spp)", valor = NA, p = wil$p.value),
  data.frame(prueba = "Paired Wilcoxon (13 spp)", valor = NA, p = wil13$p.value),
  data.frame(prueba = paste("Mantel", tab_mantel$intervalo), valor = tab_mantel$r, p = tab_mantel$p),
  data.frame(prueba = paste("PGLS", tab_pgls$variable), valor = tab_pgls$media_km, p = tab_pgls$p)))
add("2c_species_data", w)
saveWorkbook(wb, "Results_DR_circular_R.xlsx", overwrite = TRUE)
print(tab_grupos); print(kw); print(mw); cat("FiSSE p =", p_fisse, "\n")
cat("Spearman DR completo vs podado =", round(cor_podado, 3), "\n")
print(tab_essim); print(tab_circ); print(wil); print(wil13)
print(tab_mantel); print(tab_pgls)
