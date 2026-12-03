R Notebook
================

------------------------------------------------------------------------

# Tutoriel DADA2

------------------------------------------------------------------------

## Principe de DADA2

Le principe de DADA2 (Divisive Amplicon Denoising Algorithm) repose sur
une approche statistique et paramétrique conçue pour corriger les
erreurs de séquençage d’Illumina et identifier, retrouver les vraies
séquences biologiques présentes dans l’échantillon (les ASV, Amplicon
Sequence Variants) en distinguant les variants réels des erreurs de
séquençage, sans passer par le regroupement arbitraire en OTU
(généralement à 97% de similarité).

Les grandes étapes et les principes clés de son fonctionnement :

- Modélisation des erreurs (Error Rates) : Contrairement aux méthodes
  traditionnelles qui utilisent des filtres de qualité fixes, DADA2
  apprend un modèle d’erreur spécifique à partir de propres données de
  séquençage. Il estime la probabilité qu’un nucléotide soit substitué
  par un autre en fonction des scores de qualité Phred fournis par la
  machine.

- Correction des erreurs : Grâce à DADA 2, l’algorithme discerne le
  bruit de séquençage et de PCR des réelles variations biologiques. Il
  corrige les erreurs de lecture pour identifier les séquences uniques
  exactes (les ASV).

- Fusion des lectures appariées (Merge Pairs) : Pour les amplicons dont
  les lectures avant (R1) et arrière (R2) se chevauchent (comme la
  région V4), DADA2 assemble les paires pour reconstituer la séquence
  complète avec une grande pécision.

- Suppression des chimères : L’algorithme détecte et élimine les
  séquences chimériques (artefacts de PCR formés par la fusion de deux
  templates différents), qui fausseraient l’estimation de la diversité
  microbienne.

- DADA2 permet de distinguer des souches bactériennes très proches.

On utilise a la fin le package phyloseq qui est utilisé pour l’analyse
des données de microbiote.

# Préparation

Il faut d’abord installer le package <i>“dada2”<i>. L’installation de
Bioconductor et dada2 se trouve dans le document install.

``` r
library(dada2); packageVersion("dada2")
```

    ## Loading required package: Rcpp

    ## [1] '1.40.0'

### Commentaires

En exécutant cette commande on charge le package dada2. Cela permet de
mettre les méthodes d’inférence d’erreurs et de génération d’ASV. Ce qui
est affiché c’est le numéro de version et cela garantit la
reproductibilité de l’analyse.

------------------------------------------------------------------------

``` r
path <- "/home/rstudio/DADA_2/MiSeq_SOP"
# Après avoir décompressé le fichier, accédez au répertoire contenant les fichiers fastq.
list.files(path)
```

    ##  [1] "F3D0_S188_L001_R1_001.fastq"   "F3D0_S188_L001_R2_001.fastq"  
    ##  [3] "F3D1_S189_L001_R1_001.fastq"   "F3D1_S189_L001_R2_001.fastq"  
    ##  [5] "F3D141_S207_L001_R1_001.fastq" "F3D141_S207_L001_R2_001.fastq"
    ##  [7] "F3D142_S208_L001_R1_001.fastq" "F3D142_S208_L001_R2_001.fastq"
    ##  [9] "F3D143_S209_L001_R1_001.fastq" "F3D143_S209_L001_R2_001.fastq"
    ## [11] "F3D144_S210_L001_R1_001.fastq" "F3D144_S210_L001_R2_001.fastq"
    ## [13] "F3D145_S211_L001_R1_001.fastq" "F3D145_S211_L001_R2_001.fastq"
    ## [15] "F3D146_S212_L001_R1_001.fastq" "F3D146_S212_L001_R2_001.fastq"
    ## [17] "F3D147_S213_L001_R1_001.fastq" "F3D147_S213_L001_R2_001.fastq"
    ## [19] "F3D148_S214_L001_R1_001.fastq" "F3D148_S214_L001_R2_001.fastq"
    ## [21] "F3D149_S215_L001_R1_001.fastq" "F3D149_S215_L001_R2_001.fastq"
    ## [23] "F3D150_S216_L001_R1_001.fastq" "F3D150_S216_L001_R2_001.fastq"
    ## [25] "F3D2_S190_L001_R1_001.fastq"   "F3D2_S190_L001_R2_001.fastq"  
    ## [27] "F3D3_S191_L001_R1_001.fastq"   "F3D3_S191_L001_R2_001.fastq"  
    ## [29] "F3D5_S193_L001_R1_001.fastq"   "F3D5_S193_L001_R2_001.fastq"  
    ## [31] "F3D6_S194_L001_R1_001.fastq"   "F3D6_S194_L001_R2_001.fastq"  
    ## [33] "F3D7_S195_L001_R1_001.fastq"   "F3D7_S195_L001_R2_001.fastq"  
    ## [35] "F3D8_S196_L001_R1_001.fastq"   "F3D8_S196_L001_R2_001.fastq"  
    ## [37] "F3D9_S197_L001_R1_001.fastq"   "F3D9_S197_L001_R2_001.fastq"  
    ## [39] "filtered"                      "HMP_MOCK.v35.fasta"           
    ## [41] "Mock_S280_L001_R1_001.fastq"   "Mock_S280_L001_R2_001.fastq"  
    ## [43] "mouse.dpw.metadata"            "mouse.time.design"            
    ## [45] "stability.batch"               "stability.files"

### Commentaires

Ces lignes de code permettent de définir le chemin d’accès vers un
dossier de travail contenant les données du tutoriel DADA2 (path), puis
de lister les fichiers qui s’y trouvent (list.files(path)).

Cela permet de vérifier que l’on est bien positionné dans le bon dossier
et que l’on a accès aux fichiers de séquençage bruts au format FASTQ
(nommés avec des motifs comme \_R1_001.fastq et \_R2_001.fastq) avant de
lancer le traitement.

Le téléchargement des données MiSeq_SOP se situe dans le document
import_data.

------------------------------------------------------------------------

``` r
# Les noms de fichiers fastq «forward» et «reverse» ont le format suivant : SAMPLENAME_R1_001.fastq et SAMPLENAME_R2_001.fastq
fnFs <- sort(list.files(path, pattern="_R1_001.fastq", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_R2_001.fastq", full.names = TRUE))
# Extraire les noms d'échantillons, en partant du principe que les noms de fichiers respectent le format : SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
```

### Commentaires

Ce bloc de code permet de localiser, trier et structurer les fichiers de
séquençage bruts (au format FASTQ) pour que R puisse les traiter de
manière ordonnée. En fonction des données d’un article le nom des fastq
peuvent changer.

<i>fnFs \<- sort(list.files(path, pattern=“\_R1_001.fastq”, full.names =
TRUE))<i>

- Recherche dans le dossier <i>path<i> tous les fichiers correspondant
  au motif des lectures “avant” (forward) : \_R1_001.fastq.
- <i>full.names = TRUE<i> permet de récupèrer le chemin d’accès complet
  (et pas seulement le nom du fichier).
- <i>sort()<i> permet de trier les fichiers par ordre alphabétique pour
  s’assurer que les lectures forward et reverse correspondent bien dans
  le même ordre par la suite.

<i>fnRs \<- sort(list.files(path, pattern=“\_R2_001.fastq”, full.names =
TRUE))<i>

- Fait exactement la même chose pour les lectures “arrière” (reverse),
  identifiées par le motif \_R2_001.fastq.

<i>sample.names \<- sapply(strsplit(basename(fnFs), “\_“),”\[“, 1)<i>

- Permet d’extraire automatiquement le nom de chaque échantillon
  (<i>sample.names<i>).
- Il prend le nom de base du fichier (<i>basename<i>), le découpe à
  chaque caractère souligné (\_) grâce à <i>strsplit<i>, et récupère le
  premier élément (<i>\[ 1 \]<i>), qui correspond précisément au nom de
  l’échantillon.

------------------------------------------------------------------------

Maintenant que les fichiers sont bien identifiés et associés à leurs
noms d’échantillons, la suite consiste à inspecter les profils de
qualité de ces lectures (plotQualityProfile) pour décider où
couper/filtrer les séquences.

# Inspecter les profils de qualité de lecture

## Visualisation des profils de qualité des lectures directes

``` r
plotQualityProfile(fnFs[1:2])
```

![](DADA_2_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

### Commentaires

Ce code permet de contrôler la qualité des données brutes. Elle génère
un graphique représentant les profils de qualité des scores Phred pour
les lectures forward (R1) des deux premiers échantillons.

### Interprétation

- Axe X (horizontal) représente la position du nucléotide le long de la
  lecture (de la 1ère base jusqu’à la fin, par exemple 250 pb).
- Axe Y (vertical) Représente le score de qualité Phred.
- La carte thermique en niveaux de gris représente la fréquence de
  chaque score de qualité à chaque position de base.
- La ligne verte est le scores de qualité moyen à chaque position.
- La ligne orange réprésente les quartiles de la distribution des scores
  de qualité.
- La ligne rouge indique la proportion normalisée de lectures s’étendant
  au moins jusqu’à cette position.

Au début de la lecture, les scores sont généralement très élevés
(souvent au-dessus de 35 ou 40), ce qui indique une excellente fiabilité
des premiers nucléotides séquencés.

Vers la fin de la lecture, on observe presque toujours une chute
progressive des scores de qualité. Cette dégradation est propre à la
technologie de séquençage Illumina (perte de synchronisation des
clusters au fil des cycles).

Dans l’article de Kozich et al. (2013), les auteurs soulignent ce
phénomène dans leur étude : « les erreurs augmentent sur la longueur des
lectures, la seconde lecture ayant un taux d’erreur plus élevé que la
première ».

Il faut supprimer les derniers nucléotides afin d’éviter les erreurs
moins bien contrôlées qui peuvent survenir à cet endroit. Ici, on enlève
les séquences directes à la position **240**, là où commence les pics.

------------------------------------------------------------------------

``` r
plotQualityProfile(fnRs[1:2])
```

![](DADA_2_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

### Commentaires

Cette commande est exactement la même que la précédente, mais cette fois
c’est pour les lectures “arrière” (reverse). Donc ce code génère un
graphique représentant les profils de qualité des scores Phred pour les
lectures reverse (R2) des deux premiers échantillons.

### Interprétation

Il y a une qualité plus faible que les lectures forward. Si on observez
ce graphique à côté de celui des R1, on remarquere que les scores de
qualité chutent beaucoup plus rapidement et de manière plus marquée sur
les lectures reverse (R2).

Il faut supprimer les derniers nucléotides afin d’éviter les erreurs
moins bien contrôlées qui peuvent survenir à cet endroit. Ici, on enlève
les séquences directes à la position **160**, là où commence les pics.

Il faut faire attention quand on tronque car si on coupe trop les
séquences ne pourrons pas se renconter et aussi si on en laisse trop il
ne pourrons pas se reconnaitre. Il faut laisser environ 20 nucléotides
en commun. Les séquences doivent se chevaucher après troncature afin de
pouvoir être fusionnées.

Ici dans l’article on utilise des données de séquençage V4 donc 2x250,
ce qui permet un chevauchement quasi complet des séquences directes et
inverses en se basant sur un rognage entièrement guidé par les scores de
qualité.

------------------------------------------------------------------------

# Filtrer et découper

``` r
# Placer les fichiers filtrés dans le sous-répertoire « filtered/ »
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names
```

### Commentaires

Ces lignes de code servent à préparer les chemins de destination et les
noms des fichiers filtrés qui seront générés lors de la prochaine étape
de nettoyage.

<i>filtFs \<- file.path(path, “filtered”, paste0(sample.names,
“\_F_filt.fastq.gz”))<i>

- Crée les chemins d’accès complets où seront stockés les fichiers
  forward (R1) après filtrage.
- <i>file.path<i> assemble proprement les dossiers.
- <i>paste0(sample.names, “\_F_filt.fastq.gz”)<i> prend chaque nom
  d’échantillon et lui ajoute le suffixe <i>\_F_filt.fastq.gz<i>
  (indiquant qu’il s’agit du fichier forward filtré et compressé).
- Le dossier de destination sera un sous-dossier nommé <i>filtered<i> à
  l’intérieur de votre répertoire de travail (<i>path<i>).

<i>filtRs \<- file.path(path, “filtered”, paste0(sample.names,
“\_R_filt.fastq.gz”))<i>

- Fait exactement la même chose pour les fichiers reverse (R2), en leur
  attribuant le suffixe <i>\_R_filt.fastq.gz<i> dans le même
  sous-dossier <i>filtered<i>

<i>names(filtFs) \<- sample.names<i> et <i>names(filtRs) \<-
sample.names<i>

- Associent un nom à chaque élément de ces vecteurs. Cela permet à DADA2
  de garder une correspondance propre entre chaque fichier de sortie et
  son échantillon d’origine.

------------------------------------------------------------------------

``` r
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(240,160),
              maxN=0, maxEE=c(2,2), truncQ=2, rm.phix=TRUE,
              compress=TRUE, multithread=FALSE)
head(out)
```

    ##                               reads.in reads.out
    ## F3D0_S188_L001_R1_001.fastq       7793      7113
    ## F3D1_S189_L001_R1_001.fastq       5869      5299
    ## F3D141_S207_L001_R1_001.fastq     5958      5463
    ## F3D142_S208_L001_R1_001.fastq     3183      2914
    ## F3D143_S209_L001_R1_001.fastq     3178      2941
    ## F3D144_S210_L001_R1_001.fastq     4827      4312

### Commentaires

Cette commande réalise le filtrage et le rognage (trimming) des lectures
de séquençage, puis stocke les résultats dans la variable <i>out<i> dont
<i>head(out)<i> affiche les premières lignes.

Plus en détail :

- <i>fnFs<i>, <i>filtFs<i>, <i>fnRs<i>, <i>filtRs<i> sont les fichiers
  d’entrée (forward et reverse bruts) et les fichiers de sortie.
- truncLen = c(240, 160) c’est lui qui rogne en longueur.
  - 240 : Tronque les lectures forward (R1) à 240 nucléotides.
  - 160 : Tronque les lectures reverse (R2) à 160 nucléotides.

Nous utiliserons les paramètres de filtrage standard.

- <i>maxN = 0<i> interdit la présence de bases ambiguës. Tout read
  contenant un N sera éliminé.
- <i>maxEE = c(2, 2)<i> est le nombre maximal d’erreurs attendues
  (Expected Errors) autorisé par read. Ici, on autorise au maximum 2
  erreurs cumulées par read forward et 2 par read reverse. C’est un
  filtre de qualité beaucoup plus rigoureux que de se baser uniquement
  sur une moyenne.
- <i>truncQ = 2<i> permet de tronques une lecture dès qu’il rencontre un
  score de qualité Phred inférieur ou égal à 2.
- <i>rm.phix = TRUE<i> permet de supprimer automatiquement les reads
  correspondant au génome du phage PhiX
- <i>compress = TRUE<i> permet de compresser les fichiers de sortie au
  format .fastq.gz.
- <i>multithread = FALSE<i> permet de désactiver le calcul en parallèle.
- <i>out<i> est un tableau de comptage qui résume, pour chaque
  échantillon, le nombre de reads en entrée (reads in) et le nombre de
  reads conservés après filtrage (reads out).
- La commande head(out) permet d’afficher les 6 premières lignes de ce
  tableau pour vérifier rapidement que la grande majorité des reads
  passe les filtres

------------------------------------------------------------------------

# Les taux d’erreur

L’algorithme DADA2 utilise un modèle d’erreur paramétrique <i>err<i> et
chaque jeu de données d’amplicons possède un ensemble différent de taux
d’erreur.

``` r
errF <- learnErrors(filtFs, multithread=TRUE)
```

    ## 33514080 total bases in 139642 reads from 20 samples will be used for learning the error rates.

### Commentaires

<i>learnErrors<i> c’est la fonction qui analyse les fichiers de
séquences filtrés pour calculer le taux d’erreur de la machine de
séquençage.

<i>filtFs<i> c’est le vecteur contenant les chemins vers vos fichiers de
lecture forward filtrés.

<i>multithread = TRUE<i> permet d’activer le calcul en parallèle sur
plusieurs cœurs du processeur pour accélérer cette étape qui demande pas
mal de calculs mathématiques.

------------------------------------------------------------------------

``` r
errR <- learnErrors(filtRs, multithread=TRUE)
```

    ## 22342720 total bases in 139642 reads from 20 samples will be used for learning the error rates.

### Commentaires

C’est la même chose que le code au-dessus mais pour les reverse.

------------------------------------------------------------------------

``` r
plotErrors(errF, nominalQ=TRUE)
```

    ## Warning in scale_y_log10(): log-10 transformation introduced infinite values.

    ## Warning: Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](DADA_2_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

### Commentaires

On visualise le modèle d’erreur avec plotErrors() pour vérifier que les
taux d’erreur estimés s’accordent bien avec les observations réelles.

Sur les graphes Les points représentent les taux d’erreur observés pour
chaque score de qualité. La courbe noire montre les taux d’erreur
estimés et la courbe rouge représente les taux d’erreur attendus selon
la définition nominale du score Q.

On peut voir que les taux d’erreur estimés correspondent bien aux taux
observés et les taux d’erreur diminuent avec l’amélioration de la
qualité, comme prévu.

### Interprétation

On observe bien que le taux d’erreur diminue fortement à mesure que le
score de qualité augmente. Un score de qualité élevé correspond
logiquement à une probabilité d’erreur quasi nulle.

La ligne noire doit suivre fidèlement la tendance des points noirs
observés. Si la courbe suit bien les points, cela signifie que le modèle
d’erreur a correctement “compris” le profil du run de séquençage et
qu’il sera fiable pour corriger les erreurs par la suite.

------------------------------------------------------------------------

# Inférence d’échantillon

``` r
dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
```

    ## Sample 1 - 7113 reads in 1979 unique sequences.
    ## Sample 2 - 5299 reads in 1639 unique sequences.
    ## Sample 3 - 5463 reads in 1477 unique sequences.
    ## Sample 4 - 2914 reads in 904 unique sequences.
    ## Sample 5 - 2941 reads in 939 unique sequences.
    ## Sample 6 - 4312 reads in 1267 unique sequences.
    ## Sample 7 - 6741 reads in 1756 unique sequences.
    ## Sample 8 - 4560 reads in 1438 unique sequences.
    ## Sample 9 - 15637 reads in 3590 unique sequences.
    ## Sample 10 - 11413 reads in 2762 unique sequences.
    ## Sample 11 - 12017 reads in 3021 unique sequences.
    ## Sample 12 - 5032 reads in 1566 unique sequences.
    ## Sample 13 - 18075 reads in 3707 unique sequences.
    ## Sample 14 - 6250 reads in 1479 unique sequences.
    ## Sample 15 - 4052 reads in 1195 unique sequences.
    ## Sample 16 - 7369 reads in 1832 unique sequences.
    ## Sample 17 - 4765 reads in 1183 unique sequences.
    ## Sample 18 - 4871 reads in 1382 unique sequences.
    ## Sample 19 - 6504 reads in 1709 unique sequences.
    ## Sample 20 - 4314 reads in 897 unique sequences.

### Commentaires

Cette ligne est l’étape d’inférence des variants de séquence (dénoisage)
pour les lectures forward.

<i>dada()<i> c’est la fonction principale de l’algorithme DADA2.
Contrairement aux méthodes traditionnelles qui regroupent les séquences
par similarité, cette fonction utilise le modèle statistique d’erreurs
pour identifier les véritables séquences biologiques exactes, appelées
ASV (Amplicon Sequence Variants).

<i>err = errF<i> on met ici le modèle d’erreur <i>(errF)<i> que l’on
vient de calculer avec <i>learnErrors()<i>. C’est grâce à cette matrice
de taux d’erreur que l’algorithme sait statistiquement si une variation
entre deux séquences est due à une erreur de la machine ou à une réelle
mutation biologique.

Ici, l’algorithme analyse l’abondance des séquences et leurs scores de
qualité. Il sépare les séquences en fonction de leur probabilité d’avoir
été générées par erreur à partir d’une séquence parente plus abondante.
Il est capable de distinguer deux séquences qui ne diffèrent que d’un
seul nucléotide.

------------------------------------------------------------------------

``` r
dadaRs <- dada(filtRs, err=errR, multithread=TRUE)
```

    ## Sample 1 - 7113 reads in 1660 unique sequences.
    ## Sample 2 - 5299 reads in 1349 unique sequences.
    ## Sample 3 - 5463 reads in 1335 unique sequences.
    ## Sample 4 - 2914 reads in 853 unique sequences.
    ## Sample 5 - 2941 reads in 880 unique sequences.
    ## Sample 6 - 4312 reads in 1286 unique sequences.
    ## Sample 7 - 6741 reads in 1803 unique sequences.
    ## Sample 8 - 4560 reads in 1265 unique sequences.
    ## Sample 9 - 15637 reads in 3414 unique sequences.
    ## Sample 10 - 11413 reads in 2522 unique sequences.
    ## Sample 11 - 12017 reads in 2771 unique sequences.
    ## Sample 12 - 5032 reads in 1415 unique sequences.
    ## Sample 13 - 18075 reads in 3290 unique sequences.
    ## Sample 14 - 6250 reads in 1390 unique sequences.
    ## Sample 15 - 4052 reads in 1134 unique sequences.
    ## Sample 16 - 7369 reads in 1635 unique sequences.
    ## Sample 17 - 4765 reads in 1084 unique sequences.
    ## Sample 18 - 4871 reads in 1161 unique sequences.
    ## Sample 19 - 6504 reads in 1502 unique sequences.
    ## Sample 20 - 4314 reads in 732 unique sequences.

### Commentaires

C’est la même chose que le code précédent mais pour les reverse.

------------------------------------------------------------------------

``` r
dadaFs[[1]]
```

    ## dada-class: object describing DADA2 denoising results
    ## 128 sequence variants were inferred from 1979 input unique sequences.
    ## Key parameters: OMEGA_A = 1e-40, OMEGA_C = 1e-40, BAND_SIZE = 16

### Commentaires

Cette commande permet d’extraire et d’afficher les résultats détaillés
de l’inférence des variants (le débruitage) pour le premier échantillon
de votre jeu de données.

DADA2 a identifié 128 variants de séquence réels parmi les 1979
séquences uniques du premier échantillon.

------------------------------------------------------------------------

# Fusionner les lectures appariées

``` r
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)
```

    ## 6540 paired-reads (in 107 unique pairings) successfully merged out of 6891 (in 197 pairings) input.

    ## 5028 paired-reads (in 101 unique pairings) successfully merged out of 5190 (in 157 pairings) input.

    ## 4986 paired-reads (in 81 unique pairings) successfully merged out of 5267 (in 166 pairings) input.

    ## 2595 paired-reads (in 52 unique pairings) successfully merged out of 2754 (in 108 pairings) input.

    ## 2553 paired-reads (in 60 unique pairings) successfully merged out of 2785 (in 119 pairings) input.

    ## 3646 paired-reads (in 55 unique pairings) successfully merged out of 4109 (in 157 pairings) input.

    ## 6079 paired-reads (in 81 unique pairings) successfully merged out of 6514 (in 198 pairings) input.

    ## 3968 paired-reads (in 91 unique pairings) successfully merged out of 4388 (in 187 pairings) input.

    ## 14233 paired-reads (in 143 unique pairings) successfully merged out of 15355 (in 352 pairings) input.

    ## 10528 paired-reads (in 120 unique pairings) successfully merged out of 11165 (in 278 pairings) input.

    ## 11154 paired-reads (in 137 unique pairings) successfully merged out of 11797 (in 298 pairings) input.

    ## 4349 paired-reads (in 85 unique pairings) successfully merged out of 4802 (in 179 pairings) input.

    ## 17431 paired-reads (in 153 unique pairings) successfully merged out of 17812 (in 272 pairings) input.

    ## 5850 paired-reads (in 81 unique pairings) successfully merged out of 6095 (in 159 pairings) input.

    ## 3716 paired-reads (in 86 unique pairings) successfully merged out of 3894 (in 147 pairings) input.

    ## 6865 paired-reads (in 99 unique pairings) successfully merged out of 7191 (in 187 pairings) input.

    ## 4426 paired-reads (in 67 unique pairings) successfully merged out of 4603 (in 127 pairings) input.

    ## 4576 paired-reads (in 101 unique pairings) successfully merged out of 4739 (in 174 pairings) input.

    ## 6092 paired-reads (in 109 unique pairings) successfully merged out of 6315 (in 173 pairings) input.

    ## 4269 paired-reads (in 20 unique pairings) successfully merged out of 4281 (in 28 pairings) input.

``` r
# Examiner le data.frame issu de la fusion à partir du premier échantillon
head(mergers[[1]])
```

    ##                                                                                                                                                                                                                                                       sequence
    ## 1 TACGGAGGATGCGAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGCAGGCGGAAGATCAAGTCAGCGGTAAAATTGAGAGGCTCAACCTCTTCGAGCCGTTGAAACTGGTTTTCTTGAGTGAGCGAGAAGTATGCGGAATGCGTGGTGTAGCGGTGAAATGCATAGATATCACGCAGAACTCCGATTGCGAAGGCAGCATACCGGCGCTCAACTGACGCTCATGCACGAAAGTGTGGGTATCGAACAGG
    ## 2 TACGGAGGATGCGAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGCCTGCCAAGTCAGCGGTAAAATTGCGGGGCTCAACCCCGTACAGCCGTTGAAACTGCCGGGCTCGAGTGGGCGAGAAGTATGCGGAATGCGTGGTGTAGCGGTGAAATGCATAGATATCACGCAGAACCCCGATTGCGAAGGCAGCATACCGGCGCCCTACTGACGCTGAGGCACGAAAGTGCGGGGATCAAACAGG
    ## 3 TACGGAGGATGCGAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGGCTGTTAAGTCAGCGGTCAAATGTCGGGGCTCAACCCCGGCCTGCCGTTGAAACTGGCGGCCTCGAGTGGGCGAGAAGTATGCGGAATGCGTGGTGTAGCGGTGAAATGCATAGATATCACGCAGAACTCCGATTGCGAAGGCAGCATACCGGCGCCCGACTGACGCTGAGGCACGAAAGCGTGGGTATCGAACAGG
    ## 4 TACGGAGGATGCGAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGGCTTTTAAGTCAGCGGTAAAAATTCGGGGCTCAACCCCGTCCGGCCGTTGAAACTGGGGGCCTTGAGTGGGCGAGAAGAAGGCGGAATGCGTGGTGTAGCGGTGAAATGCATAGATATCACGCAGAACCCCGATTGCGAAGGCAGCCTTCCGGCGCCCTACTGACGCTGAGGCACGAAAGTGCGGGGATCGAACAGG
    ## 5 TACGGAGGATGCGAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGCAGGCGGACTCTCAAGTCAGCGGTCAAATCGCGGGGCTCAACCCCGTTCCGCCGTTGAAACTGGGAGCCTTGAGTGCGCGAGAAGTAGGCGGAATGCGTGGTGTAGCGGTGAAATGCATAGATATCACGCAGAACTCCGATTGCGAAGGCAGCCTACCGGCGCGCAACTGACGCTCATGCACGAAAGCGTGGGTATCGAACAGG
    ## 6 TACGGAGGATGCGAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGGATGCCAAGTCAGCGGTAAAAAAGCGGTGCTCAACGCCGTCGAGCCGTTGAAACTGGCGTTCTTGAGTGGGCGAGAAGTATGCGGAATGCGTGGTGTAGCGGTGAAATGCATAGATATCACGCAGAACTCCGATTGCGAAGGCAGCATACCGGCGCCCTACTGACGCTGAGGCACGAAAGCGTGGGTATCGAACAGG
    ##   abundance forward reverse nmatch nmismatch nindel prefer accept
    ## 1       579       1       1    148         0      0      1   TRUE
    ## 2       470       2       2    148         0      0      2   TRUE
    ## 3       449       3       4    148         0      0      1   TRUE
    ## 4       430       4       3    148         0      0      2   TRUE
    ## 5       345       5       6    148         0      0      1   TRUE
    ## 6       282       6       5    148         0      0      2   TRUE

### Commentaires

Ici ce code permet l’assemblage des lectures directes et inverses pour
obtenir les séquences complètes débruitées, suivi de l’affichage des
premières lignes du résultat pour le premier échantillon. Cet assemblage
est permis en alignant les lectures directes débruitées avec le
complément inverse des lectures inverses débruitées qui convient. Puis
cela permet de reconstruire la séquence complète, appelée contig.

<i>mergePairs()<i> c’est la fonction qui permet de fusionner les
lectures forward et les lectures reverse de chaque fragment d’ADN.

<i>dadaFs<i>, <i>filtFs<i>, <i>dadaRs<i>, <i>filtRs<i> permet de fournir
à la fonction les résultats de débruitage ainsi que les chemins des
fichiers filtrés correspondants. DADA2 a besoin des lectures filtrées
d’origine pour aligner les séquences qui se chevauchent.

Par défaut, la fusion des lectures n’est validée que si les séquences
avant et arrière partagent une zone de chevauchement d’au moins 12 bases
parfaitement identiques.

<i>verbose = TRUE<i> permet d’afficher un rapport textuel dans la
console indiquant combien de lectures ont pu être fusionnées avec succès
pour chaque échantillon.

<i>head(mergers\[\[1\]\])<i> permet de visualiser les 6 premières lignes
du tableau de fusion pour le premier échantillon.

------------------------------------------------------------------------

# Construire une table de séquence

Maintement, il faut construire un tableau de variantes de séquences
d’amplicons.

``` r
seqtab <- makeSequenceTable(mergers)
dim(seqtab)
```

    ## [1]  20 293

la construction officielle de la table des ASV et la vérification de ses
dimensions

### Commentaires

<i>seqtab \<- makeSequenceTable(mergers)<i>

- <i>makeSequenceTable()<i> c’est une fonction qui rassemble les
  lectures fusionnées de tous vos échantillons dans un unique tableau
  global (une matrice).

<i>dim(seqtab)<i> cela permet d’afficher les dimension du tableau sous
la forme de \[nombre_de_ligne, nombre_de_colonnes\].

### Interprétation

Le résultat 20 293 correspond :

- Les 20 lignes sont les 20 échantillons qui ont été traités avec succès
  et ont tous conservé des données valides jusqu’à cette étape. Aucun
  échantillon n’a été perdu en route.
- Les 293 sont les 293 variants de séquences uniques (ASV) au total dans
  l’ensemble du groupe.

------------------------------------------------------------------------

``` r
# Examiner la répartition des longueurs des séquences
table(nchar(getSequences(seqtab)))
```

    ## 
    ## 251 252 253 254 255 
    ##   1  88 196   6   2

### Commentaires

<i>getSequences(seqtab)<i> permet d’extraire la séquence d’ADN de chaque
colonne de la table d’ASV.

<i>nchar(…)<i> permet de calculer le nombre de caractères (la longueur
exacte en paires de bases) de chaque séquence d’ADN.

<i>table(…)<i> permet de créer un tableau de fréquences pour compter
combien d’ASV ont telle ou telle longueur.

### Interprétation

Le tableau :

- La première ligne c’est la longueur de la séquence en paires de bases.
- La deuxième ligne c’est le nombre d’ASV (la quantité de variants
  uniques qui ont cette longueur exacte).

Lorsque l’on exécute cette ligne de code on affiche une liste de
longueurs d’ADN associées à un nombre d’ASV.

Les résultats de ce tableau sont cohérent car pour un ciblage précis de
la région V4 de l’ARN 16S (comme l’indique l’article de Kozich et
al. avec des lectures chevauchantes), la grande majorité des ASV doit se
concentrer sur une longueur bien précise et constante (généralement
autour de 250 à 254 nucléotides).

La quasi-totalité des ASV ont presque la même longueur attendue, cela
motre que l’amplification et l’assemblage ont fonctionné de manière très
propre.

Mais si on avais observé des longueurs de séquences aberrantes (beaucoup
plus courtes ou beaucoup plus longues), cela aurai pu nous indiquer des
produits d’amplification non spécifiques, des amorces mal coupées ou des
artefacts.

------------------------------------------------------------------------

# Supprimer les chimères

``` r
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
```

    ## Identified 61 bimeras out of 293 input sequences.

``` r
dim(seqtab.nochim)
```

    ## [1]  20 232

### Commentaires

<i>removeBimeraDenovo()<i> c’est un fonction conçue pour détecter et
éliminer les séquences chimériques (bimeras).

<i>method = “consensus”<i> permet d’indiquer à l’algorithme comment
identifier les chimères. La méthode par consensus examine chaque
échantillon individuellement, puis applique un critère global pour
décider si une séquence est chimérique ou non.

<i>verbose = TRUE<i> permet d’afficher un rapport textuel dans la
console indiquant le pourcentage et le nombre exact de séquences
chimériques détectées et supprimées.

<i>dim(seqtab.nochim)<i> permet de vérifier les dimensions du nouveau
tableau après nettoyage.

### Interprétation

Qu’est-ce qu’une chimère ?

Pendant la PCR, il arrive qu’un brin d’ADN s’arrête prématurément, puis
vienne se relancer sur une autre matrice d’ADN au cycle suivant. Cela
crée un faux “hybride” (une chimère) entre deux bactéries différentes.
Si on ne les supprime pas, ces artefacts faussent complètement la
diversité biologique.

Les 20 lignes (les échantillons) ne bougent pas. Le nombre
d’échantillons reste identique. Aucun échantillon n’a été supprimé, ils
ont tous survécu au nettoyage.

Les colonnes diminuent (les faux variants sont éliminés). Le nombre de
colonnes passe de 293 à 232 un nombre plus petit.

Les colonnes diminuent parce que la différence (par exemple, les ~43
colonnes en moins) correspond aux chimères. Des erreurs de PCR (des
bouts d’ADN collés par erreur ensemble) que l’algorithme a repérées et
jetées à la poubelle.

------------------------------------------------------------------------

``` r
sum(seqtab.nochim)/sum(seqtab)
```

    ## [1] 0.9640374

### Commentaires

Ce calcul divise le nombre total de lectures (reads) après la
suppression des chimères par le nombre total de lectures avant cette
étape.

### Interprétation

Le résultat es 0,964 soit 96,4. On a donc conservé 96,4 % des lectures
de départ. Seules 3,6 % des lectures ont été identifiées comme des
chimères et éliminées.

Conserver plus de 90 à 95 % des lectures après la suppression des
chimères est le signe d’une amplification PCR propre et d’une très bonne
qualité générale des données de séquençage.

En fonction d’un jeu de données à l’autre, la féquence des séquences
chimérique varie beaucoup et dépend de facteurs tels que les procédures
expérimentales et la complexité de l’échantillon.

Dans l’étude de l’article utiliser par ce tuto, les chimère représentent
environ 21% des variant de séquences fusionnés, mais en tenant compte de
leur abondance, elles ne représentent plus qu’environ 4 % des lectures
de séquences fusionnées.

------------------------------------------------------------------------

# Suivi des lectures

Maintenant, on va regarder le nombre de lectures qui ont franchi chaque
étape du processus :

``` r
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))

colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)
```

    ##        input filtered denoisedF denoisedR merged nonchim
    ## F3D0    7793     7113      6976      6979   6540    6528
    ## F3D1    5869     5299      5227      5239   5028    5017
    ## F3D141  5958     5463      5331      5357   4986    4863
    ## F3D142  3183     2914      2799      2830   2595    2521
    ## F3D143  3178     2941      2822      2868   2553    2519
    ## F3D144  4827     4312      4151      4228   3646    3507

### Commentaires

<i>getN \<- function(…)<i> permet de créer un petit outil pour compter
facilement le nombre de séquences restantes.

<i>track \<- cbind(…)<i> permet de rassembler dans un seul et même
tableau toutes les étapes clés (le départ, le filtrage, la correction,
l’assemblage et le nettoyage final).

<i>colnames / rownames<i> permet de donner des noms clairs aux colonnes
et aux lignes (les noms de vos échantillons).

<i>head(track)<i> permet d’afficher les premières lignes de ce tableau
récapitulatif.

### Interprétation

Le tableau permet de suivre chaque échantillon un par un et de vérifier
qu’il ne perd pas trop de séquences en cours de route. Il faut
surveiller si un échantillon se retrouve avec un nombre de séquences
anormalement bas (ou zéro) à la fin, cela signifie qu’il a un problème
de qualité et qu’il faudra peut-être l’écarter de la suite de l’étude.

Mais ici on peut voir que nous avons conservé la majorité de nos données
brutes, et il n’y a pas de baisse excessive associée à une étape
particulière.

------------------------------------------------------------------------

# Attribuer une taxonomie

``` r
taxa <- assignTaxonomy(seqtab.nochim, "/home/rstudio/DADA_2/silva_nr99_v138.2_toGenus_trainset.fa.gz", multithread=TRUE)
```

### Commentaires

<i>assignTaxonomy(…)<i> c’est la fonction de DADA2 qui sert à donner un
nom (une identité biologique) à chacun de vos ASV.

Le fichier de référence (silva_nr99_v138.2_toGenus_trainset.fa.gz) :
C’est une immense base de données officielle (appelée SILVA) que l’on
téléchargé sur le document import_data. Elle sert de dictionnaire. DADA2
compare l’ADN des ASV de l’article avec cette base pour identifier à
quelle bactérie ils appartiennent.

### Interprétation

<i>taxa<i> contient un grand tableau où chaque ligne correspond à un
ASV, et les colonnes donnent sa classification du plus général au plus
précis (Règne, Embranchement, Classe, Ordre, Famille, Genre).

Cela sert à transformer les séquences d’ADN brutes en vrais noms de
bactéries.

------------------------------------------------------------------------

``` r
taxa <- addSpecies(taxa, "/home/rstudio/DADA_2/silva_v138.2_assignSpecies.fa.gz")
```

### Commentaires

<i>addSpecies(…)<i> C’est une fonction de DADA2 qui vient compléter le
tableau de classification.

Le fichier silva_v138.2_assignSpecies.fa.gz : C’est le dictionnaire
d’espèces que l’on téléchargé sur le document import_data. La fonction
s’en sert pour comparer les ASV de l’article avec des séquences de
référence connues à 100 %.

### Interprétation

Le tableau de taxonomie (taxa) est enrichi. Jusqu’à présent, les
bactéries étaient identifiées jusqu’au genre mais maintenant cette étape
essaie d’aller encore plus loin en précisant l’espèce exacte lorsque
c’est possible grâce à une correspondance parfaite.

------------------------------------------------------------------------

``` r
taxa.print <- taxa 
rownames(taxa.print) <- NULL
head(taxa.print)
```

    ##      Kingdom    Phylum         Class         Order           Family          
    ## [1,] "Bacteria" "Bacteroidota" "Bacteroidia" "Bacteroidales" "Muribaculaceae"
    ## [2,] "Bacteria" "Bacteroidota" "Bacteroidia" "Bacteroidales" "Muribaculaceae"
    ## [3,] "Bacteria" "Bacteroidota" "Bacteroidia" "Bacteroidales" "Muribaculaceae"
    ## [4,] "Bacteria" "Bacteroidota" "Bacteroidia" "Bacteroidales" "Muribaculaceae"
    ## [5,] "Bacteria" "Bacteroidota" "Bacteroidia" "Bacteroidales" "Bacteroidaceae"
    ## [6,] "Bacteria" "Bacteroidota" "Bacteroidia" "Bacteroidales" "Muribaculaceae"
    ##      Genus         Species
    ## [1,] NA            NA     
    ## [2,] NA            NA     
    ## [3,] NA            NA     
    ## [4,] NA            NA     
    ## [5,] "Bacteroides" NA     
    ## [6,] NA            NA

### Commentaires

<i>taxa.print \<- taxa<i> permet de faire une copie exacte du tableau de
taxonomie dans une nouvelle variable, pour ne pas modifier le tableau
original.

<i>rownames(taxa.print) \<- NULL<i> permet de supprimer les noms des
lignes (qui correspondent aux longues séquences d’ADN des ASV). Cela
évite d’avoir un affichage illisible et encombré dans la console.

<i>head(taxa.print)<i> permet d’afficher les premières lignes de ce
tableau nettoyé.

### Interprétation

Ce code permet de voir proprement à quoi ressemblent la classifications.

Ici on voit que les <i>Bacteroidota<i> sont bien représentés parmi les
taxons les plus abondants dans ces échantillons fécaux. Mais
malheureusement peu d’espèces ont pu être identifiées, car il est
souvent impossible d’établir une identification précise à partir de
juste V4 du gène 16S, et aussi parce que les bases de données de
référence couvrent peu le microbiote intestinal de la souris.

------------------------------------------------------------------------

# Évaluer la précision

``` r
unqs.mock <- seqtab.nochim["Mock",]
unqs.mock <- sort(unqs.mock[unqs.mock>0], decreasing=TRUE) # Drop ASVs absent in the Mock
cat("DADA2 inferred", length(unqs.mock), "sample sequences present in the Mock community.\n")
```

    ## DADA2 inferred 20 sample sequences present in the Mock community.

### Commentaires

<i>seqtab.nochim\[“Mock”,\]<i> permet d’isoler l’échantillon appelé
“Mock”. C’est un échantillon témoin positif (un mélange de bactéries
dont on connaît exactement la composition au départ).

<i>sort(…, decreasing=TRUE)<i> permet de ne garder que les ASV présents
dans ce témoin (compte \> 0) et les trie du plus abondant au moins
abondant.

<i>cat(…)<i> permet d’afficher un message dans la console indiquant le
nombre total d’ASV uniques que DADA2 a trouvés dans ce témoin.

### Interprétation

C’est un contrôle qualité. Vu que l’on connaissez la composition exacte
de la communauté Mock, ce test permet de vérifier si DADA2 a vu juste.
On chercher a savoir si le nombre d’ASV affiché est très proche du
nombre réel de bactéries contenues dans le témoin, cela prouve que le
pipeline est très précis et qu’il ne crée pas de faux variants

------------------------------------------------------------------------

``` r
mock.ref <- getSequences(file.path(path, "HMP_MOCK.v35.fasta"))
match.ref <- sum(sapply(names(unqs.mock), function(x) any(grepl(x, mock.ref))))
cat("Of those,", sum(match.ref), "were exact matches to the expected reference sequences.\n")
```

    ## Of those, 20 were exact matches to the expected reference sequences.

### Commentaires

<i>mock.ref \<- …<i> cela permet de charger le fichier de référence
officiel (HMP_MOCK.v35.fasta) qui contient les vraies séquences ADN du
témoin (la communauté Mock que l’on est censé trouver).

<i>match.ref \<- …<i> cela permet de comparer les ASV trouvés dans
l’échantillon témoin (Mock) avec cette liste officielle pour voir s’ils
correspondent parfaitement.

<i>cat(…)<i> affiche le nombre de séquences qui correspondent exactement
à la réalité attendue.

### Interprétation

Si le chiffre affiché est égal (ou très proche) du nombre total d’ASV de
votre témoin, cela prouve que l’analyse fonctionne à la perfection. On
n’a pratiquement aucune erreur, et les bactéries identifiées sont
bonnes. Ici on voie bien que le chiffre affiché est égale (20).

Cela veut dire que la communauté simulée contenait 20 souches
bactériennes et DADA2 a lui identifié 20 ASV correspondant exactement
aux génomes de référence des membres attendus de la communauté. Le
pourcentage d’erreurs qui subsiste dans les données après traitement par
DADA2 pour cet échantillon est de 0 %.

------------------------------------------------------------------------

# Phyloseq

## Principe phyloseq

Le package phyloseq est un outil conçu pour l’analyse, la manipulation
et la visualisation de données de microbiome. Une fois les données
structurées dans un objet phyloseq on peut les visualiser en générant
des graphiques de diversité (alpha-diversité, bêta-diversité). On peut
filter et agréger les données en regroupant les abondances par niveau
taxonomique et on peut exporter les données en transférant les données
vers d’autres packages statistiques.

Les principes de son fonctionnement :

Le principe fondamental de phyloseq est de centraliser toutes les
données d’une étude de microbiome au sein d’un seul et même objet R
cohérent. En écologie microbienne, les analyses croisent plusieurs types
de données hétérogène. Phyloseq regroupe ces données dans une structure
unifiée composée de plusieurs “tables”.

- OTU table (ou ASV table) c’est une matrice d’abondance qui indique le
  nombre de fois que chaque variant (ASV ou OTU) a été observé dans
  chaque échantillon (lignes = taxons/ASV, colonnes = échantillons).

- Taxonomy table (tax_table) c’est une table de classification
  taxonomique qui associe chaque ASV à son lignage (Règne, Phylum,
  Classe, Ordre, Famille, Genre, Espèce).

- Sample data (sample_data) c’est les métadonnées associées aux
  échantillons, sous forme de tableau (lignes = échantillons, colonnes =
  variables).

- Phylogenetic tree (phy_tree) c’est l’arbre phylogénétique qui relie
  les différents ASV entre eux sur le plan de l’évolution.

- Reference sequences (refseq) : Les séquences ADN exactes (brins d’ADN)
  associées à chaque ASV.

### Instalation igraph, phyloseq, Biostring et ggplot2

``` r
install.packages("igraph", type = "source")
```

    ## Installing package into '/usr/local/lib/R/site-library'
    ## (as 'lib' is unspecified)

``` r
BiocManager::install("phyloseq", update = FALSE)
```

    ## 'getOption("repos")' replaces Bioconductor standard repositories, see
    ## 'help("repositories", package = "BiocManager")' for details.
    ## Replacement repositories:
    ##     CRAN: https://p3m.dev/cran/__linux__/noble/latest

    ## Bioconductor version 3.23 (BiocManager 1.30.27), R 4.6.1 (2026-06-24)

    ## Warning: package(s) not installed when version(s) same as or greater than current; use
    ##   `force = TRUE` to re-install: 'phyloseq'

``` r
library(phyloseq); packageVersion("phyloseq")
```

    ## [1] '1.56.0'

``` r
library(Biostrings); packageVersion("Biostrings")
```

    ## Loading required package: BiocGenerics

    ## Loading required package: generics

    ## 
    ## Attaching package: 'generics'

    ## The following objects are masked from 'package:base':
    ## 
    ##     as.difftime, as.factor, as.ordered, intersect, is.element, setdiff,
    ##     setequal, union

    ## 
    ## Attaching package: 'BiocGenerics'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     IQR, mad, sd, var, xtabs

    ## The following objects are masked from 'package:base':
    ## 
    ##     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    ##     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    ##     get, grep, grepl, is.unsorted, lapply, Map, mapply, match, mget,
    ##     order, paste, pmax, pmax.int, pmin, pmin.int, Position, rank,
    ##     rbind, Reduce, rownames, sapply, saveRDS, table, tapply, unique,
    ##     unsplit, which.max, which.min

    ## Loading required package: S4Vectors

    ## Loading required package: stats4

    ## 
    ## Attaching package: 'S4Vectors'

    ## The following object is masked from 'package:utils':
    ## 
    ##     findMatches

    ## The following objects are masked from 'package:base':
    ## 
    ##     expand.grid, I, unname

    ## Loading required package: IRanges

    ## 
    ## Attaching package: 'IRanges'

    ## The following object is masked from 'package:phyloseq':
    ## 
    ##     distance

    ## Loading required package: XVector

    ## Loading required package: Seqinfo

    ## 
    ## Attaching package: 'Biostrings'

    ## The following object is masked from 'package:base':
    ## 
    ##     strsplit

    ## [1] '2.80.2'

Biostrings : C’est un package qui permet de manipuler des séquences
biologiques (chaînes d’ADN, d’ARN ou de protéines).

``` r
library(ggplot2); packageVersion("ggplot2")
```

    ## [1] '4.0.3'

ggplot2 : C’est une bibliothèque pour créer des graphiques.

``` r
theme_set(theme_bw())
```

### Commentaires

<i>theme_set(…)<i> C’est une fonction de la bibliothèque graphique
ggplot2 qui permet de définir un style visuel par défaut pour tous les
graphiques.

<i>theme_bw()<i> C’est le style choisi, qui signifie “Black and White”.
Il applique un fond blanc épuré, des axes noirs bien nets et une grille
grise discrète.

Cette commande change l’esthétique des graphiques pour donner un aspect
propre et facile à lire.

------------------------------------------------------------------------

``` r
samples.out <- rownames(seqtab.nochim)
subject <- sapply(strsplit(samples.out, "D"), `[`, 1)
gender <- substr(subject,1,1)
subject <- substr(subject,2,999)
day <- as.integer(sapply(strsplit(samples.out, "D"), `[`, 2))
samdf <- data.frame(Subject=subject, Gender=gender, Day=day)
samdf$When <- "Early"
samdf$When[samdf$Day>100] <- "Late"
rownames(samdf) <- samples.out
```

### Commentaires

Ce bloc de code sert à créer un tableau de métadonnées en extrayant des
informations directement à partir de leurs noms.

<i>rownames(seqtab.nochim)<i> permet de récupèrer la liste des noms des
20 échantillons.

<i>strsplit et substr<i> permet de découper les noms pour en extraire
des informations cachées (par exemple, le jour du prélèvement).

<i>samdf \<- data.frame(…)<i> permet de rassembler toutes ces
informations dans un tableau de données avec trois colonnes : Subject,
Gender, et Day.

<i>samdf\$When \<- …<i> permet de créer une nouvelle colonne qui classe
les prélèvements en deux catégories : “Early” (les premiers jours) ou
“Late” (après 100 jours).

Ce code nous permet de faire un tableau de métadonnées qui nous permet
après de faire de statistiques et des graphiques.

------------------------------------------------------------------------

``` r
ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows=FALSE),
               sample_data(samdf),
               tax_table(taxa))
ps <- prune_samples(sample_names(ps) != "Mock", ps) 
```

### Commentaires

<i>phyloseq(…)<i> c’est un fonction qui assemble et fusionne les trois
éléments en un objet unique et structuré ( on le nomme <i>ps<i>).

Les trois éléments sont :

- Le tableau des abondances d’ADN (<i>seqtab.nochim<i>).
- La carte d’identité des échantillons (<i>samdf<i>).
- Le dictionnaire des noms de bactéries (<i>taxa<i>).

<i>prune_samples(sample_names(ps) != “Mock”, ps)<i> permet de retirer
l’échantillon “Mock” de cet objet final.

Ce code permet de créer la base de données centrale et officielle
(l’objet phyloseq) qui va nous suivre pour toutes les analyses
statistiques et graphiques à venir.

On retire le Mock car il a déjà rempli son rôle de contrôle qualité
(pour vérifier que vos séquences étaient exactes), mais il ne fait pas
partie des vrais sujets de votre étude. On le jette de cet objet final
pour qu’il ne fausse pas les calculs de diversité et les comparaisons
entre vos 20 échantillons.

------------------------------------------------------------------------

``` r
dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))
ps
```

    ## phyloseq-class experiment-level object
    ## otu_table()   OTU Table:         [ 232 taxa and 19 samples ]
    ## sample_data() Sample Data:       [ 19 samples by 4 sample variables ]
    ## tax_table()   Taxonomy Table:    [ 232 taxa by 7 taxonomic ranks ]
    ## refseq()      DNAStringSet:      [ 232 reference sequences ]

### Commentaires

<i>Biostrings::DNAStringSet(taxa_names(ps))<i> permet de récupèrer les
longues séquences d’ADN qui servaient de noms aux bactéries.

<i>merge_phyloseq(ps, dna)<i> permet d’intègrer ces séquences d’ADN
directement à l’intérieur de l’objet phyloseq pour qu’elles y restent
rangées.

<i>taxa_names(ps) \<- paste0(“ASV”, seq(ntaxa(ps)))<i> permet de
remplacer les suites de lettres d’ADN par des noms courts et propres :
ASV1, ASV2, ASV3… jusqu’à ASV232.

### Interprétation

Ce code permet de remplacer les séquences d’ADN complète par des noms
courts pour les ASV. C’est plus pratique d’avoir des noms courts pour
travailler avec des tableux et des visualisation de phyloseq. Par
contre, on conserve quand même les séquences d’ADN complètes. Les
séquences d’ADN des ASV sont stockées dans <i>refseq<i> de l’objet
phyloseq et peuvent être récupérées grâce à refseq(ps). Les taxons sont
également renommés par des nom courts et c’est ces nom couts des taxons
qui apparaîtront dans les tableux et les graphiques.

Le résumé affiché confirme que l’objet phyloseq (ps) est complet et prêt
pour les analyses.

- <i>otu_table() \[ 232 taxa and 19 samples \]<i> : Il reste 232
  variantes bactériennes (ASV) réparties sur 19 échantillons (20
  échantillons de départ, moins le témoin “Mock” qu’on a retiré).
- <i>sample_data() \[ 19 samples by 4 sample variables \]<i> : Les 19
  échantillons ont bien leur carte d’identité à 4 critères (Sujet, Sexe,
  Jour, Période Early/Late).
- <i>tax_table() \[ 232 taxa by 7 taxonomic ranks \]<i> : Chacun des 232
  ASV possède sa classification complète.
- <i>refseq() \[ 232 reference sequences \]<i> : Les vraies séquences
  d’ADN sont bien enregistrées en arrière-plan, associées à leurs noms
  propres (ASV1, etc.).

Donc les données sont nettoyées, renommées et structurées. On peut
passer aux graphiques et aux statistiques de diversité.

------------------------------------------------------------------------

## Visualiser l’alpha-diversité :

``` r
plot_richness(ps, x="Day", measures=c("Shannon", "Simpson"), color="When")
```

    ## Warning in estimate_richness(physeq, split = TRUE, measures = measures): The data you have provided does not have
    ## any singletons. This is highly suspicious. Results of richness
    ## estimates (for example) are probably unreliable, or wrong, if you have already
    ## trimmed low-abundance taxa from the data.
    ## 
    ## We recommended that you find the un-trimmed data and retry.

    ## Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
    ## ℹ Please use tidy evaluation idioms with `aes()`.
    ## ℹ See also `vignette("ggplot2-in-packages")` for more information.
    ## ℹ The deprecated feature was likely used in the phyloseq package.
    ##   Please report the issue at <https://github.com/joey711/phyloseq/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](DADA_2_files/figure-gfm/unnamed-chunk-32-1.png)<!-- -->

### Commentaires

<i>plot_richness(…)<i> c’est une fonction du package phyloseq conçue
pour calculer et afficher la diversité alpha (la richesse et
l’équitabilité des espèces à l’intérieur de chaque échantillon).

<i>x=“Day”<i> permet de placer le temps (en jours) sur l’axe horizontal.

<i>measures=c(“Shannon”, “Simpson”)<i> permet de calculer et d’afficher
avec deux indices écologiques :

- <i>Shannon<i> permet de prendre en compte à la fois le nombre
  d’espèces et leur répartition (sensible aux espèces rares).
- <i>Simpson<i> permet de mettre davantage l’accent sur les espèces
  dominantes.

<i>color=“When”<i> permet d’associer une couleur aux points en fonction
de la période (Early en orange ou Late en bleu) définie dans les
métadonnées.

### Interprétation

En analysant chacun des graphiques individuellement, on peut observer
que :

- Les deux graphiques mettent en évidence deux groupes de prélèvements
  distincts sur l’axe un groupe au tout début de l’étude (jours 0 à 10,
  classés Early en orange) et un second groupe beaucoup plus tardif
  (autour des jours 140 à 150, classés Late en bleu).

- Pour le graphique sur l’indice de Shannon on voit :

  - Des valeurs oscillent globalement entre 3.0 et 4.0.
  - On observe une variabilité un peu plus prononcée chez les sujets au
    début (Early), avec quelques échantillons atteignant des scores
    élevés (proches de 4.0), traduisant une diversité microbiote riche
    au démarrage.

- Pour le graphique sur l’indice de Simpson on voit :

  - Des valeurs élevées et resserrées (généralement au-dessus de 0.92)
    pour l’ensemble des échantillons.
  - Cela indique une forte régularité au sein des communautés
    bactériennes. Il n’y a pas une seule espèce ultra-dominante qui
    écrase toutes les autres, quelle que soit la période.

Maintenant on peut analyser les deux graphiques en même temps. Si on
observe l’axe vertical (des scores des indices de Shannon et Simpson),
on voit :

- Un chevauchement des groupes. Les points orange et les points bleu
  couvrent globalement la même plage de valeurs.
- Il y a aussi une absence de tendance tranchée. Il n’y a pas de groupe
  qui se détache nettement en haut ou en bas du graphique. Les niveaux
  globaux de diversité restent comparables entre le début et la fin.

### Conclusion :

On voit une stabilité de la diversité alpha. Cela indique que la
richesse interne des échantillons et la répartition des espèces
(l’équitabilité) ne s’effondrent pas et n’explosent pas globalement
entre les deux périodes. Il y a aucune différence évidente dans la
diversité alpha entre les échantillons précoces et tardifs. Avoir une
diversité alpha similaire ne veut pas dire que les échantillons
contiennent les mêmes bactéries. Deux communautés peuvent avoir
exactement le même score de Shannon tout en étant composées d’espèces
totalement différentes. Et pour savoir si les échantillons contiennent
les mêmes bactéries il faut faire la diversité bêta.

C’est pour cette raison qu’en écologie microbienne, on ne s’arrête pas à
la diversité alpha. Il faut aussi regarder la diversité bêta (via des
analyses d’ordination comme les distances de Bray-Curtis) pour voir si,
malgré une diversité interne stable, la composition des espèces a
totalement changé au cours du temps.

------------------------------------------------------------------------

## Analyses d’ordination

``` r
# Convertir les données en proportions adaptées aux distances de Bray-Curtis
ps.prop <- transform_sample_counts(ps, function(otu) otu/sum(otu))
ord.nmds.bray <- ordinate(ps.prop, method="NMDS", distance="bray")
```

    ## Run 0 stress 0.08043117 
    ## Run 1 stress 0.143287 
    ## Run 2 stress 0.094772 
    ## Run 3 stress 0.08043116 
    ## ... New best solution
    ## ... Procrustes: rmse 6.609149e-07  max resid 1.614771e-06 
    ## ... Similar to previous best
    ## Run 4 stress 0.0807634 
    ## ... Procrustes: rmse 0.01056934  max resid 0.03254089 
    ## Run 5 stress 0.08616061 
    ## Run 6 stress 0.08616061 
    ## Run 7 stress 0.08043117 
    ## ... Procrustes: rmse 4.144452e-06  max resid 1.10264e-05 
    ## ... Similar to previous best
    ## Run 8 stress 0.1297739 
    ## Run 9 stress 0.08043117 
    ## ... Procrustes: rmse 1.093843e-06  max resid 2.635409e-06 
    ## ... Similar to previous best
    ## Run 10 stress 0.08043117 
    ## ... Procrustes: rmse 5.350785e-07  max resid 1.378993e-06 
    ## ... Similar to previous best
    ## Run 11 stress 0.08076338 
    ## ... Procrustes: rmse 0.01052874  max resid 0.03240824 
    ## Run 12 stress 0.08043117 
    ## ... Procrustes: rmse 7.472195e-07  max resid 1.491492e-06 
    ## ... Similar to previous best
    ## Run 13 stress 0.08076342 
    ## ... Procrustes: rmse 0.01058086  max resid 0.03257821 
    ## Run 14 stress 0.08616061 
    ## Run 15 stress 0.1334791 
    ## Run 16 stress 0.1228545 
    ## Run 17 stress 0.08076338 
    ## ... Procrustes: rmse 0.01053859  max resid 0.03244048 
    ## Run 18 stress 0.08076338 
    ## ... Procrustes: rmse 0.01053717  max resid 0.03243606 
    ## Run 19 stress 0.08076338 
    ## ... Procrustes: rmse 0.01053061  max resid 0.03241458 
    ## Run 20 stress 0.08616061 
    ## *** Best solution repeated 5 times

### Commentaires

<i>transform_sample_counts(ps, function(otu) otu/sum(otu))<i> permet de
convertir les comptes bruts de séquences en abondances relatives
(proportions), ce qui permet de normaliser les échantillons pour qu’ils
soient comparables, indépendamment de leur profondeur de séquençage
totale.

<i>ordinate(…, method=“NMDS”, distance=“bray”)<i> permet de lancer une
ordination par NMDS (Non-metric Multidimensional Scaling) basée sur la
distance de Bray-Curtis. Cet outil permet de calculer les différences de
composition microbienne (diversité bêta) entre tous vos échantillons
pour pouvoir les projeter sur un graphique en 2 dimensions.

### Interprétation

Le paramètre à regarder dans le resultat est le stress. Le meilleur
score de stress affiché est d’environ 0,0804 (run 0 mais aussi dans
d’autre). Pour interpréter un stress en NMDS il faut savoir que :

- **\< 0.05** : Excellent
- **\< 0.10** : Très bon (fiable, c’est le cas ici)
- **\< 0.20** : Correct / acceptable
- **\> 0.20** : À interpréter avec prudence (mauvaise représentation en
  2D).

Ici les valeurs de stress (autour de 0,08 à 0,13) est bien. Cela
signifie que l’algorithme a réussi à compresser les données
multidimensionnelles dans un espace à 2 dimensions sans trop de
distorsion. Le graphique d’ordination d’après sera fiable et robuste
pour analyser les regroupements de vos échantillons.

------------------------------------------------------------------------

## Visualiser la bêta-diversité :

``` r
plot_ordination(ps.prop, ord.nmds.bray, color="When", title="Bray NMDS")
```

![](DADA_2_files/figure-gfm/unnamed-chunk-34-1.png)<!-- -->

### Commentaires

<i>plot_ordination(…)<i> c’est la fonction de phyloseq qui prend les
résultats du calcul d’ordination (le NMDS juste avant) et les transforme
en un graphique visuel en 2 dimensions.

<i>color=“When”<i> permet de colorer chaque point selon sa période
(Early en orange, Late en bleu) pour voir visuellement si les
échantillons se regroupent par similarité de composition.

### Interprétation

Le graphique montre que l’ordination met en évidence une nette
séparation entre les échantillons Late et Early.

On peut voir une césure horizontale. Tous les échantillons de la période
Early (en orange) se regroupent strictement sur la partie droite du
graphique. Tous les échantillons de la période Late (en bleu) se
regroupent de l’autre côté, sur la partie gauche. Il y a une absence de
chevauchement. Il y a un espace vide net entre les deux groupes (à
l’exception d’un point orange isolé vers le bas qui représente une
particularité individuelle). Les microbiotes des deux périodes ne se
ressemblent pas du tout sur le plan de la composition.

### Conclusion :

En combinant ce graphique avec celui de la diversité alpha vu juste
avant, on peut dire que :

- La diversité alpha (richesse interne) était stable. Les sujets
  hébergeaient globalement le même nombre d’espèces et le même équilibre
  au début et à la fin de l’étude.
- La diversité bêta (composition des espèces) a totalement changé. Grâce
  au NMDS, on voit que la nature de ces espèces a complètement changé.
  Les bactéries présentes au jour 0 ont été supplantées ou ont évolué
  pour laisser place à un cortège bactérien complètement différent au
  jour 150, tout en conservant un niveau de diversité globale similaire.

------------------------------------------------------------------------

## Diagramme à barres

``` r
top20 <- names(sort(taxa_sums(ps), decreasing=TRUE))[1:20]
ps.top20 <- transform_sample_counts(ps, function(OTU) OTU/sum(OTU))
ps.top20 <- prune_taxa(top20, ps.top20)
plot_bar(ps.top20, x="Day", fill="Family") + facet_wrap(~When, scales="free_x")
```

![](DADA_2_files/figure-gfm/unnamed-chunk-35-1.png)<!-- -->

### Commentaires

<i>top20 \<- names(sort(taxa_sums(ps), decreasing=TRUE))\[1:20\]<i>
permet de trier tous les ASV du plus abondant au moins abondant, puis de
sélectionner les 20 plus importants de l’ensemble du jeu de données.

<i>ps.top20 \<- transform_sample_counts(…)<i> permet de convertir les
comptes bruts en proportions (abondances relatives) pour que les
échantillons soient comparables.

<i>ps.top20 \<- prune_taxa(top20, ps.top20)<i> permet de filtrer l’objet
pour ne garder que ces 20 ASV phares.

<i>plot_bar(…, fill=“Family”) + facet_wrap(~When, scales=“free_x”)<i>
permet de créer un diagramme en barres empilées coloré par famille
bactérienne, en séparant visuellement les échantillons de la période
Early de ceux de la période Late.

### Interprétation

Ce diagramme ne montre que rien ne ressort vraiment de la distribution
taxonomique des 20 premières séquences pour expliquer la différenciation
précoce-tardive.

Il y a une grande similarité visuelle. Si l’on compare les barres de la
période Early et celles de la période Late, on constate qu’elles sont
dominées par les mêmes blocs de couleurs, en particulier la grande bande
bleue représentant la famille des <i>Muribaculaceae<i>, ainsi que les
<i>Bacteroidaceae<i> (en rouge) ou les <i>Rikenellaceae<i> (en violet).

Il y a une contradiction avec le NMDS. Bien que l’analyse d’ordination
précédente (le NMDS) ait prouvé que les échantillons des deux périodes
formaient deux groupes distincts, ce diagramme des 20 taxons les plus
abondants ne montre pas de rupture visuelle massive.

La distinction entre le début et la fin de l’étude ne vient pas d’un
bouleversement total des grandes familles dominantes (qui restent
globalement les mêmes), mais plutôt de variations plus fines, de
rééquilibrages subtils des proportions ou de modifications au niveau
d’ASV moins abondants.

Il y a quelques différence à noter :

- Il y a une régularité au niveau du profil Late. Les barres de la
  période Late ont une structure de couleurs et de proportions beaucoup
  plus homogène et stable d’un échantillon à l’autre. On voit plus de
  <i>Lactobacillaceae<i> (en turquoise) et de <i>Erysipelotrichaceae<i>
  (en marron) par rapport a la partie Early qui n’en ont presque pas.
- Il y a une variabilité au niveau de la période Early. On observe
  davantage de fluctuations au début. Par exemple, certains échantillons
  présentent des proportions plus variables de <i>Lactobacillaceae<i>
  (en turquoise) ou des blocs divers, ainsi qu’une barre grise plus
  visible (les NA ou taxons non classés). Ici on voit plus de
  <i>Lachnospiraceae<i> (en vert) par rapport a la partie Late qui n’en
  ont presque pas.
