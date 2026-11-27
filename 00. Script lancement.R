library(openxlsx)
library(ade4)

setwd("../Projet-diversité-fonctionnelle/data")
getwd()
d <- read.xlsx("data_S2.xlsx", sheet = 1)
str(d)

colSums(is.na(d)) # 2NA seed mass, 5 pour OFL, 1LPC

d[is.na(d$seed_mass), "SpeciesName"] # species missing seed_mass
d[is.na(d$LPC), "SpeciesName"] # 
d[is.na(d$OFL), "SpeciesName"] # species missing seed_mass
summary(d$OFL)

d$OFL <- NULL # Retiring OFL column

#A partir de valeur trouvé dans la biblio :
d$seed_mass[d$SpeciesName == "Geranium_dissectum"] <- 2.61 #Geranium dissectum = 2.61 mg
d$seed_mass[d$SpeciesName == "Festuca_rubra"]      <- 1.06 #Festuca rubra = 1.06 mg
# Pour la valeur de LPC de Helictochloa bromoides, aucune info dans la biblio
#soit on retire la ligne, soit on lui attribue la moyenne

#Regardons les distributions corrélation entre variable
num_vars <- c("PopGrowthRate", "RPH", "seed_mass", "LeafArea", "SLA", "LDMC", "LNC", "LPC")
cor(d[, num_vars], use = "pairwise.complete.obs")      # matrice de Pearson


par(mfrow = c(2, 4))
for (v in num_vars) {
  hist(d[[v]], main = v, xlab = "", col = "grey80", border = "white")
}


#Necessite de log RPH, seed mass et leaf area à cause de l'asymétrie
d_log <- d
d_log[c("seed_mass", "LeafArea", "RPH")] <- log10(d[c("seed_mass", "LeafArea", "RPH")])
for (v in num_vars) hist(d_log[[v]], main = v, xlab = "", col = "grey80", border = "white")
par(mfrow = c(1, 1))


#PCA pour visualiser les données
ok  <- complete.cases(d_log[, num_vars]) # retire la ligne avec le NA dans LPC

# PCA sur les données log-transformées
pca <- dudi.pca(d_log[ok, num_vars], 
                scale = TRUE, #centrée reduire
                scannf = FALSE, 
                nf = 4)# on garde 4 dimensions
# Variance expliquée par axe
round(100 * pca$eig / sum(pca$eig), 1)
barplot(pca$eig, main = "Valeurs propres")   # éboulis

# Cercle de corrélation (axes 1 et 2)
s.corcircle(pca$co, xax = 1, yax = 2)

# Contributions des variables aux axes
inertia.dudi(pca, col.inertia = TRUE)$col.abs

grp <- factor(d_log$species_group[ok])
levels(grp)   # vérifie l'ordre : decreaser, increaser, stable

grp  <- factor(d_log$species_group[ok], levels = c("decreaser", "stable", "increaser"))
cols <- c("blue", "grey60", "red")
pct  <- round(100 * pca$eig / sum(pca$eig), 1)

par(mfrow = c(1, 2), mar = c(1, 1, 2, 1))

# Cercle de corrélation
s.corcircle(pca$co, xax = 1, yax = 2, clabel = 1,
            sub = paste0("Variables (", pct[1], "% + ", pct[2], "%)"), csub = 1.2)

# Individus par groupe, sans traits vers les centroïdes, ellipses légères
s.class(pca$li, fac = grp, xax = 1, yax = 2, col = cols,
        cstar = 0, cellipse = 1.5, clabel = 1, cpoint = 1.5,
        grid = FALSE, addaxes = TRUE,
        sub = "Espèces", csub = 1.2)

#c'est pour du visuel, mais à partir de là on va créer
#probablement un GLM pour prédire le PopGrowth avec une selection de variable
#via AIC

