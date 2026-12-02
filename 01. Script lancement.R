library(openxlsx)
library(ade4)
library(randomForest)
library(MASS)
library(ggplot2)
library(dplyr)
library(tidyr)

setwd("../Projet-diversit--fonctionnelle/data")
getwd()
d <- read.xlsx("data_S2.xlsx", sheet = 1)
str(d)
head(d)
colSums(is.na(d)) # 2NA seed mass, 5 pour OFL, 1LPC

d[is.na(d$seed_mass), "SpeciesName"] # Les espèces pour lesquelles il manque une valeur de seed mass
d[is.na(d$LPC), "SpeciesName"] # Les espèces pour lesquelles il manque une valeur LPC
d[is.na(d$OFL), "SpeciesName"] # Les espèces pour lesquelles il manque une valeur OFL
summary(d$OFL)

#d$OFL <- NULL # Retiré la colonne OFL 
#Essaie avec une méthode d'imputation des données ImputePCA ou na.roughfix



#A partir de valeur trouvé dans la biblio :
d$seed_mass[d$SpeciesName == "Geranium_dissectum"] <- 2.61 #Geranium dissectum = 2.61 mg
d$seed_mass[d$SpeciesName == "Festuca_rubra"]      <- 1.06 #Festuca rubra = 1.06 mg
# Pour la valeur de LPC de Helictochloa bromoides, aucune info dans la biblio
#soit on retire la ligne, soit on lui attribue la moyenne
d$BotanicalFamily[d$BotanicalFamily=="Scrophulariaceae"] <- "Plantaginaceae"
table(d$species_group)

#Regardons les distributions corrélation entre variable
num_vars <- c("OFL","PopGrowthRate", "RPH", "seed_mass", "LeafArea", "SLA", "LDMC", "LNC", "LPC")
cor(d[, num_vars], use = "pairwise.complete.obs")      # matrice de Pearson


par(mfrow = c(3, 3))
for (v in num_vars) {
  hist(d[[v]], main = v, xlab = "", col = "grey80", border = "white")
}
par(mfrow = c(1, 1))


#Necessite de log RPH, seed mass et leaf area à cause de l'asymétrie
d_log <- d
d_log[c("seed_mass", "LeafArea", "RPH")] <- log10(d[c("seed_mass", "LeafArea", "RPH")])
par(mfrow = c(3, 3))
for (v in num_vars) hist(d_log[[v]], main = v, xlab = "", col = "grey80", border = "white")
par(mfrow = c(1, 1))


# Imputation du NA de LPC avec imputePCA
X     <- d_log[, num_vars]
X_imp <- na.roughfix(X)



colSums(is.na(X_imp))   # 0 partout

# PCA sur les données log-transformées et imputées
pca <- dudi.pca(X_imp,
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

grp <- factor(d_log$species_group)
levels(grp)   # vérifie l'ordre : decreaser, increaser, stable

grp  <- factor(d_log$species_group, levels = c("decreaser", "stable", "increaser"))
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


#####Partie question 1 : construction modèle GLM

# Les vecteur avec les 8 traits explicatifs, sans la variable réponse
traits <- c("OFL", "RPH", "seed_mass", "LeafArea", "SLA", "LDMC", "LNC", "LPC")

# Imputation des traits uniquement
X_traits <- na.roughfix(d_log[, traits])#imputation par la médiane car corrélation faible
colSums(is.na(X_traits))   # 0 partout

# Données du modèle : traits centrés-réduits + réponse
dat <- data.frame(PGR = d_log$PopGrowthRate, scale(X_traits))

# Modèle complet et colinéarité

full <- glm(PGR ~ ., data = dat, family = gaussian)

# Sélection par AIC
best <- stepAIC(full, direction = "both")
summary(best)


# Équivalent avec lm, plus le R² ajusté
m_lm <- lm(PGR ~ OFL + LDMC + LPC, data = dat)
summary(m_lm)
summary(m_lm)$r.squared
summary(m_lm)$adj.r.squared

# Diagnostics
par(mfrow = c(2, 2)); plot(best); par(mfrow = c(1, 1))

#Modèle avec les imputations exclu (enlever les 5 lignes)
sp_exclu <- c("Brachypodium_pinnatum", "Festuca_rubra", "Geranium_dissectum",
              "Trifolium_campestre", "Trifolium_repens")
# Jeu de données sans les espèces à NA (aucune imputation)
keep <- !(d_log$SpeciesName %in% sp_exclu) & complete.cases(d_log[, traits])
sum(keep)    # nombre d'espèces conservées

dat2 <- data.frame(PGR = d_log$PopGrowthRate[keep],
                   scale(d_log[keep, traits]))

full2 <- glm(PGR ~ ., data = dat2, family = gaussian)
best2 <- stepAIC(full2, direction = "both")
summary(best2)
#On peut garder le modèle avec les valeurs imputés pour OFL l'effet n'est pas dépendant de ça

#Figure modèle complet
ci <- confint.default(full)
coefs <- data.frame(
  trait = rownames(ci),
  est   = coef(full),
  low   = ci[, 1],
  high  = ci[, 2]
) %>%
  filter(trait != "(Intercept)") %>%
  mutate(statut = factor(ifelse(trait %in% names(coef(best)), "selected", "dropped"),
                         levels = c("selected", "dropped")))

ggplot(coefs, aes(x = est, y = reorder(trait, est), colour = statut)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = low, xmax = high), size = 0.8) +
  scale_colour_manual(values = c("selected" = "black", "dropped" = "grey75")) +
  labs(x = "Change on population growth rate (λ), full model",
       y = NULL, colour = NULL) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")
####


# 2. PGR en fonction de chaque trait retenu
long <- dat %>%
  mutate(group = factor(d_log$species_group,
                        levels = c("decreaser", "stable", "increaser"))) %>%
  pivot_longer(c(OFL, LDMC, LPC), names_to = "trait", values_to = "value")

ggplot(long, aes(x = value, y = PGR)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60") +
  geom_point(aes(colour = group), size = 2.2, alpha = 0.85) +
  geom_smooth(method = "lm", colour = "black", fill = "grey80") +
  scale_colour_manual(values = c(decreaser = "blue", stable = "grey60", increaser = "red")) +
  facet_wrap(~ trait, scales = "free_x") +
  labs(x = "Valeur du trait (centrée-réduite)", y = "PopGrowthRate", colour = NULL) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")



#####Deuxième question
#approché famille et genre

#lambda de pagel, variation des traits au sein de la phylogenie sur le taux de croissance
#de la population

####

#########FAIT Solenn 27.11.2026

#répartition des espèces dans les familles
table(d$BotanicalFamily) 
#on a 4 familles avec 1 seule sp 
#Boraginaceae     
#Plantaginaceae          
#Scrophulariaceae --> deviendra potentiellement Plantaginaceae 
#Cistaceae       


#répartition des espèces dans les différents types de cycles
table(d$LifeCycle)
#on a 18 annuelles et 35 pérennes 

#répartition des espèces dans les formes de vie 
table(d$LifeForm)
#on a une seule Géophyte 
# c'est Ornithogalum_kochii   -->    Liliaceae --> dames de 11h 

croissantes=subset(d, species_group=="increaser") 
décroissantes=subset(d, species_group=="decreaser")
stables=subset(d, species_group=="stable")

#dans les groupes croissants, comment ça se réparti ? 
table(croissantes$BotanicalFamily)

table(croissantes$LifeCycle) #on a 14 annuelles et 10 perennes
table(croissantes$LifeForm) # on a la géophytes, des hemicryptophyres et des therophytes 
#donc avec l'augmentation de la perturbation et la baisse du stress on perd : 
# les Chamaephyte 


# dans les groupes décroissants on : 
table(décroissantes$BotanicalFamily)
table(décroissantes$LifeCycle) # y a que des pérennes qui ont un taux de croissance négatif avec l'augmentation de la perturbation
table(décroissantes$LifeForm)
# les Chamaephyte et Hemicryptophyte sont décroissantes --> c'est logique 


#dans les espèces stables on a : 
table(stables$BotanicalFamily)
table(stables$LifeCycle)
table(stables$LifeForm)


#################################
##graphes 
par(mar = c(5, 4, 4, 2))   # laisse de la place en bas pour les noms

barplot(table(d$LifeCycle, d$species_group), beside = TRUE, legend = TRUE,
        names.arg = c("Decrease", "Increase", "Stable"),
        main = "Cycles de vie par groupe", ylab = "Nombre d'espèces")
barplot(table(d$LifeForm, d$species_group), beside = TRUE, legend = TRUE,
        names.arg = c("Decrease", "Increase", "Stable"),
        main = "Formes de vie par groupe")

# Familles d'un groupe 
barplot(table(croissantes$BotanicalFamily), las = 2, main = "Familles - increasers")
barplot(table(décroissantes$BotanicalFamily), las = 2, main = "Familles - increasers")
barplot(table(stables$BotanicalFamily), las = 2, main = "Familles - increasers")





# Ordre des groupes : decreaser, stable, increaser
ord  <- c("decreaser", "stable", "increaser")
cols <- c("blue", "grey60", "red")

# 1. Dans chaque groupe de réponse : proportion d'annuelles et de pérennes
tab_cycle <- table(d$LifeCycle, d$species_group)[, ord]
prop_cycle <- prop.table(tab_cycle, margin = 2)          # chaque colonne somme à 1

barplot(prop_cycle,
        col = c( "lightgreen","lightyellow"),
        ylim = c(0, 1),
        names.arg = paste0(ord, "\n(n = ", colSums(tab_cycle), ")"),
        ylab = "Proportion d'espèces",
        main = "Cycle de vie dans chaque groupe",
        legend.text = rownames(prop_cycle),
        args.legend = list(x = "top", horiz = TRUE, bty = "n"))
# Test d'indépendance entre cycle de vie et groupe de réponse
chi <- chisq.test(tab_cycle)
chi
chi$expected          # effectifs attendus

ord  <- c("decreaser", "stable", "increaser")
cols <- c("blue", "grey60", "red")

tab_fam <- table(d$species_group, d$BotanicalFamily)[ord, ]
tab_fam <- tab_fam[, order(colSums(tab_fam), decreasing = TRUE)]   # familles les plus riches d'abord

par(mar = c(9, 4, 3, 1))
barplot(tab_fam, col = cols, las = 2,
        ylab = "Nombre d'espèces", main = "Groupes de réponse par famille",
        legend.text = ord, args.legend = list(x = "topright", bty = "n"))

#install.packages("devtools")   # si tu ne l'as pas déjà
#remotes::install_url("https://github.com/jinyizju/V.PhyloMaker2/archive/refs/heads/master.zip")
library(V.PhyloMaker2)
#### A CONTINUER

#install.packages("ape")
#install.packages("phytools")

library(ape); library(phytools)

sp_list <- data.frame(
  species = gsub(" ", "_", trimws(as.character(d$SpeciesName))),
  genus   = sub("[ _].*", "", trimws(as.character(d$SpeciesName))),
  family  = as.character(d$BotanicalFamily),
  stringsAsFactors = FALSE
)
head(sp_list)

res <- phylo.maker(sp.list = sp_list,
                   tree = GBOTB.extended.TPL,
                   nodes = nodes.info.1.TPL,
                   scenarios = "S3")
tree_phy <- res$scenario.3
plot(tree_phy)




#if (!require("BiocManager")) install.packages("BiocManager")
#BiocManager::install("ggtree") #attention ça peut prendre du temps
library(ggtree); library(ggplot2); library(ape)

# Familles et groupes de réponse pour chaque espèce de l'arbre
fam <- setNames(as.character(d$BotanicalFamily), as.character(d$SpeciesName))[tree_phy$tip.label]

tip_data <- data.frame(
  label = tree_phy$tip.label,
  group = factor(d_log$species_group[match(tree_phy$tip.label, d_log$SpeciesName)],
                 levels = c("decreaser", "stable", "increaser"))
)

# Clades à surligner : familles d'au moins 3 espèces
big <- names(table(fam))[table(fam) >= 3]
hl  <- data.frame(
  node   = sapply(big, function(f) getMRCA(tree_phy, names(fam)[fam == f])),
  family = big
)

ggtree(tree_phy) %<+% tip_data +
  geom_hilight(data = hl, aes(node = node, fill = family), alpha = 0.3) +
  geom_tiplab(aes(colour = group), size = 3) +
  scale_colour_manual(values = c(decreaser = "blue", stable = "grey50", increaser = "red")) +
  scale_fill_brewer(palette = "Set2") +
  hexpand(0.35) +                              # laisse la place aux noms
  labs(colour = "Population trend (Lambda)", fill = "Family") +
  theme(legend.position = "left")




library(phytools)

pgr <- setNames(d_log$PopGrowthRate, d_log$SpeciesName)[tree_phy$tip.label]
phylosig(tree_phy, pgr, method = "lambda", test = TRUE)



traits_sig <- c("OFL", "LDMC", "LPC","SLA","seed_mass","LeafArea","LNC", "RPH")      # ou `traits` pour tous les traits

res_sig <- t(sapply(traits_sig, function(v) {
  x  <- setNames(d_log[[v]], d_log$SpeciesName)
  x  <- x[!is.na(x)]
  tr <- keep.tip(tree_phy, names(x))
  x  <- x[tr$tip.label]
  l  <- phylosig(tr, x, method = "lambda", test = TRUE)
  k  <- phylosig(tr, x, method = "K", test = TRUE, nsim = 1000)
  c(n = length(x), lambda = l$lambda, p_lambda = l$P, K = k$K, p_K = k$P)
}))

round(res_sig, 3)


#install.packages("phylolm")
library(phylolm)
dat_p <- dat
rownames(dat_p) <- d_log$SpeciesName
dat_p <- dat_p[tree_phy$tip.label, ]           # remet les lignes dans l'ordre de l'arbre

all(rownames(dat_p) == tree_phy$tip.label)     # doit maintenant être TRUE                  # nombre d'espèces de chaque côté

m_phy <- phylolm(PGR ~ OFL + LDMC + LPC, data = dat_p, phy = tree_phy, model = "lambda")
summary(m_phy)
phylo_seul <- phylolm(PGR ~ 1, data = dat_p, phy = tree_phy, model = "lambda")
summary(phylo_seul)
