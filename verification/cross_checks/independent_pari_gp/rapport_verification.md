# Vérification indépendante de la preuve (19/12/2026)

Objet : la conjecture principale (localisation) et la conjecture de divisibilité, pour 2n ≤ N, telles qu'elles sont démontrées dans `Distrib Chvàtal/main_v3.tex` (sections 6 à 8) et dans le plan `preuve-structurelle/preuve_mixte_lemmes.md`.

Méthode : relecture ligne à ligne, puis recalcul complet de zéro dans **PARI/GP 2.15** (un autre logiciel que celui du fil de preuve, qui utilisait Python, sympy et FLINT), en arithmétique rationnelle exacte. Je n'ai réutilisé aucun de leurs scripts. Leurs fichiers ne servent qu'à la comparaison finale. Mes scripts sont dans `scripts_gp/` et les sorties dans `sorties/`.

## 1. Verdict

**La preuve tient.** Pour tout n ≥ 3 et tout θ ≥ 1 réel, on a J_{⌊κ⌋−1} > 1 et J_{⌈κ⌉} < 1. Avec l'unimodalité, cela donne la conjecture principale (sous sa forme stricte) et la conjecture de divisibilité, pour tous N, n avec 2n ≤ N. Je n'ai trouvé aucune faille mathématique. Il reste quelques points de rédaction à préciser (§ 3) et une coquille numérique sans effet.

Attention : `main_v3.tex` présente encore le cas n ≤ 200 comme **ouvert** (tableau 2 et section « Remaining Questions »). Le calcul qui le règle (§ 2.3) n'est pas dans le papier : il faut l'y ajouter, comme preuve assistée par ordinateur.

## 2. Calculs refaits indépendamment

### 2.1 Constantes (`t2.gp`, sortie `sortie_constantes.txt`)
- Arrondis des cordes : c3(11/20) = 9,38272 → 9,383 ; c4(1/2) = 14 ; c3(31/50) = 12,18837 → 12,189 ; c4(3/10) = 6,38484 → 6,385. Conforme au papier.
- Le polynôme dominant K̄ est de degré 15 en s, à coefficients ≥ 0.
- Les sommes de queue T(m₀) sont calculées **exactement**, par une formule fermée (série Σ s^j 2^{−s}), sans troncature.
- τ_L exact (a ≤ 1/99, b ≤ 1/67) = 4,3529·10⁻⁶. Le papier donne 4,4678·10⁻⁶ et le certificat utilise 4,467781·10⁻⁶ : tous deux sont des majorants valides.
- τ_R exact (a ≤ 1/101, b ≤ 1/66) = 2,1513·10⁻⁵. Le papier et le certificat utilisent 2,2887·10⁻⁵ : majorant valide.

### 2.2 Certificats n ≥ 201 (`cert.gp`, `left.gp`, `right.gp`)
Je reconstruis G à partir des seules formules du papier :
- bornes ℓ^±, m^± ;
- sommes de Faulhaber ;
- moyenne E_l ;
- moments factoriels de BB(k; θ+1, kθ) ;
- substitution (ν, η, t), division par ν² et u = 201ν.

Les coefficients de ν⁰ et ν¹ s'annulent exactement des deux côtés.

| | Mon G | Bernstein (mon calcul) | Comparaison avec le fil de preuve |
|---|---|---|---|
| Gauche | degrés (39, 65, 38) | tous > 0, min 4,79·10⁷ | **identité exacte**, à la constante de queue près : G_fil = G_mien + (τ_mien − τ_fil)·201²·u·Den, avec τ_fil = 4467781/10¹² (`sortie_identite_gauche.txt`) |
| Droite | degrés (48, 112, 47) | tous > 0, min 6,34·10⁸ | terme principal M⁺ **identique** (tranche u = 0 : G_fil = (1+η)¹²·G_mien exactement) ; voir ci-dessous pour la borne quartique |

Côté droit, la borne quartique du fil de preuve diffère de la mienne sur deux points :
- leurs constantes de queue T_j sont des majorants arrondis, un peu plus grands que les valeurs exactes (rapport ≥ 1, `sortie_queues_quartiques.txt`) ;
- leur τ_R est plus grand que le mien.

Ma version suit exactement le raisonnement du papier, avec les queues exactes E_NB[(s)_i(1+x)^s] = (1+x)^i (i+1)!/(1−x)^{i+2}. Elle est certifiée positive. **L'inégalité de droite est donc certifiée indépendamment de leur fichier.**

### 2.3 Petits n : 3 ≤ n ≤ 200 (`smalln.gp`)
- J_k − 1 = (Num − Den)/Den. Num et Den sont obtenus **directement par la définition de J_k** (identité de cellule), sans passer par la forme discrète :
  - Num = Σ C(k,l)C(k',m) l! m!/(l+m+1)! (kθ)_{k−l}(k'θ+1)_{k'−m}(θ+1)_{l+m} ;
  - Den = (kθ+θ+1)_k (k'θ+1)_{k'}.
- J'ai recalculé moi-même les intervalles critiques en η = 1/θ ∈ [0,1], fermés :
  - à gauche, k+1 ≤ κ ≤ k+2 ;
  - à droite, k−1 ≤ κ ≤ k.
- La positivité est vérifiée par comptage exact des racines (Sturm, `polsturm`) et par le signe en trois points.
- **Résultat : 7 259 contrôles, aucun échec.** Mon décompte inclut les cas k = 0 et k' = 0 ainsi que les points frontières.
- Le script du fil de preuve (`smalln.py`, 7 250 contrôles) omet deux points frontières : (n=4, k=2, θ=1) et (n=6, k=3, θ=1). Les deux sont vrais : J = 0,9 et 20/21, ce que couvre aussi le théorème N = 2n. Mon calcul les inclut.

### 2.4 Garde-fous (ne font pas partie de la preuve, `sanity.gp`)
- Le signe de J_k − 1 coïncide avec le signe de Q_k − Q_{k+1}, calculé par la formule bêta-binomiale : 2 015 tests, aucun désaccord.
- Calcul direct de la loi hypergéométrique pour N ≤ 120 et pgcd ≥ 4 : 611 paires sur 611 conformes.

## 3. Relecture ligne à ligne

| Étape | Conclusion |
|---|---|
| Représentation Bêta, propriété de sous-suite | correct |
| Identité de cellule (signe de Q_{k+1}−Q_k = signe de 1−J_k) | correct |
| Découpage Γ(θ+1) = ζ·Γ(ν+2) | correct |
| Deux inégalités digamma | correct |
| Facteur droit L croissant | correct |
| Facteur gauche R décroissant (ρ_μ, dominance stochastique de M_k) | correct (quasi-convexité de r et r(0) ≤ 1 vérifiés) |
| Unimodalité de la famille de Pólya et pour tout (N,n) | correct |
| Réduction aux deux inégalités | correct |
| Représentation inclinée, forme discrète | correct |
| Lemme de coupure | correct |
| Bornes polynomiales des logarithmes (y compris r = 0) | correct |
| Termes principaux, (T3) | correct |
| Comparaison avec la binomiale négative | correct ((1+η)^{1+1/η} est croissante et ≤ 4) |
| Constantes de queue | correct, avec 3 points **à préciser** (a, b, c) |
| Reste quartique | correct, mais **à préciser** (d, e, f) : le texte actuel ne permet pas de reproduire Q4 |
| Certificats, théorème pour n ≥ 201 | correct ; degrés annoncés **à corriger** (g) |
| Développement non explicite (n ≥ n₀), minimiseur exact pour g grand | non revérifiés en détail : hors du chemin de la preuve des deux conjectures |

Points à préciser :
- (a) **Coquille** : le rapport (s+2)/(2(s+1))·((s+1)/s)^15 vaut 0,794404 en s = 34, pas ≤ 0,7944. Écrire 0,7945 : la suite de l'argument (λ ≤ ((m+1)/(m+2))³) n'est pas affectée.
- (b) L'énoncé du lemme de queue porte sur max_l |T3(w)−1|, alors que la domination (et le besoin de la preuve) porte sur |E_l[T3(w)]−1|. Il faut aligner l'énoncé sur la preuve.
- (c) La majoration k/k' ≤ 2,061 ne découle pas de « k ≤ ⌈2n/3⌉, k' ≥ (n−5)/3 » seul : à n = 201, cela donne 2,0612. Elle est vraie grâce à l'intégralité (pire cas n ≡ 2 mod 3, n = 203 : 408/198 = 2,0606). Une ligne suffit.
- (d) Dans V2, il faut dire que A_r est majoré par P r a (sinon les coefficients ne sont pas tous ≥ 0).
- (e) Il faut justifier qu'on peut remplacer E(s)_i par des majorants : (W1+V2)⁴ a des coefficients ≥ 0 **dans la base factorielle** (s)_i. W1 l'exige via b ≥ a/2, et V2 via Σ_{r<s}(r)_i = (s)_{i+1}/(i+1). Le passage par la base monomiale s^j est licite seulement si les queues T_j restent la même fonctionnelle linéaire.
- (f) Donner la formule fermée de la queue : E_NB(2,1/2)[(s)_i(1+x)^s] = (1+x)^i (i+1)!/(1−x)^{i+2}. Vérifiés au passage : e^{0,145} − 1 ≤ 0,15605 ; e^{0,145P} − 1 ≤ P(0,145+0,0122P) ; Σ_{r<j} r = j(j−1)/2, compensé par le −1 de l'autre somme grâce à b ≥ a.
- (g) La proposition des certificats annonce les degrés (38,65,37) et (50,124,47). Les fichiers contiennent (39,65,38) et (48,124,47). τ_L vaut 4,4678·10⁻⁶ dans le texte mais 4,467781·10⁻⁶ dans le certificat.

## 4. Ce qui reste
1. Ajouter à `main_v3.tex` le cas n ≤ 200 (7 259 polynômes, critère exact), qui y figure encore comme ouvert.
2. Corriger les points (a) à (g) ci-dessus.
3. Remplacer, côté droit, les queues arrondies du certificat par les queues exactes (§ 2.2), ou ajouter une ligne qui justifie l'arrondi.
4. Relecture humaine (Adrien ou un collègue) des sections Pólya et 8, avec ce rapport sous les yeux.

Pour relancer les calculs, à exécuter dans le dossier `scripts_gp/` :
- `gp -s 4G t2.gp` (constantes) ;
- `gp -s 8G left.gp` (environ 3 min) ;
- `gp -s 16G right.gp` (environ 16 min) ;
- `gp -s 4G run_3.gp` et les autres tranches (petits n, environ 30 min au total sur 4 cœurs) ;
- `cmpL.gp` (comparaison, nécessite `their_gauche.gp`, généré à partir de `certificat_gauche.txt`).
