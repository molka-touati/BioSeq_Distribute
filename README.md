# 🧬 BioSeq — Analyse Génomique Distribuée

Application client-serveur distribuée en Python pour l'analyse parallèle de séquences génomiques au format FASTA (comptage des bases A, T, C, G, calcul du taux de GC, détection des codons d'initiation `ATG` et transcription en ARN).

## 🏗️ Architecture Technique
- **Communication Réseau :** Sockets TCP (`SOCK_STREAM`) avec protocole de cadrage par en-tête fixe de 8 octets (`struct` `!Q`) garantissant l'intégrité des séquences génomiques.
- **Concurrence Multi-Clients :** Gestion simultanée de plusieurs utilisateurs via `multiprocessing.Process` (un processus dédié par socket client).
- **Calcul Parallèle (Map-Reduce) :** Découpage de la séquence sur tous les cœurs CPU (`multiprocessing.Pool`) avec chevauchement de `+2` bases aux frontières pour détecter les codons `ATG` sans perte ni double comptage.
- **Interface Utilisateur :** Application web interactive réalisée avec **Streamlit**.

## 🚀 Exécution du Projet

### 1. Installer les dépendances
```bash
pip install streamlit
