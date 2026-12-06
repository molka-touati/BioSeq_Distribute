import socket
import multiprocessing as mp
import pickle
import time
import struct

def envoyer_msg(sock, obj):
    data = pickle.dumps(obj)
    # On envoie d'abord la taille exacte (8 octets), puis toutes les données
    sock.sendall(struct.pack('!Q', len(data)) + data) #creer une etiquette de 8 octets comporte longueur de fichier

def recevoir_msg(sock):
    entete = b""
    while len(entete) < 8:
        morceau = sock.recv(8 - len(entete))
        if not morceau:
            return None
        entete += morceau
    taille = struct.unpack('!Q', entete)[0]
    data = b""
    while len(data) < taille:
        morceau = sock.recv(min(65536, taille - len(data)))
        if not morceau:
            break
        data += morceau
    return pickle.loads(data)

def analyser_morceau(args):
    morceau_strict, morceau_chevauche = args
    # Comptage strict (sans double comptage)
    a = morceau_strict.count("A")
    t = morceau_strict.count("T")
    c = morceau_strict.count("C")
    g = morceau_strict.count("G")
    arn = morceau_strict.replace("T", "U")

    # Comptage avec chevauchement de 2 bases (aucun codon coupé aux frontières)
    atg = morceau_chevauche.count("ATG")
    bases = "ATCG"
    for b1 in bases:
        for b2 in bases:
            for b3 in bases:
                _ = morceau_chevauche.count(b1 + b2 + b3)

    return (a, t, c, g, atg, arn)

def traiter_client(client):
    recu = recevoir_msg(client)
    if not recu:
        client.close()
        return
    nom_gene, sequence = recu

    # 1. Temps séquentiel (1 seul cœur)
    t0 = time.perf_counter()
    _ = analyser_morceau((sequence, sequence))
    temps_seq = time.perf_counter() - t0

    # 2. Découpage avec chevauchement de 2 bases aux frontières + Pool parallèle
    t1 = time.perf_counter()
    nb_coeurs = mp.cpu_count()
    taille = max(1, len(sequence) // nb_coeurs)
    taches = []
    for i in range(0, len(sequence), taille):
        strict = sequence[i : i + taille]
        chevauche = sequence[i : i + taille + 2]
        taches.append((strict, chevauche))

    with mp.Pool(processes=nb_coeurs) as pool:#distribue l'exécution de analyser_morceau sur les coeurs de pc
        resultats = pool.map(analyser_morceau, taches)

    total_A = sum(r[0] for r in resultats)
    total_T = sum(r[1] for r in resultats)
    total_C = sum(r[2] for r in resultats)
    total_G = sum(r[3] for r in resultats)
    total_ATG = sum(r[4] for r in resultats)
    arn_complet = "".join(r[5] for r in resultats)
    temps_par = time.perf_counter() - t1

    longueur = len(sequence)
    taux_gc = round(((total_G + total_C) / longueur) * 100, 2) if longueur > 0 else 0
    speedup = round(temps_seq / temps_par, 2) if temps_par > 0 else 1.0

    reponse = {
        "gene": nom_gene,
        "longueur": longueur,
        "A": total_A, "T": total_T, "C": total_C, "G": total_G,
        "GC": taux_gc,
        "ATG": total_ATG,
        "ARN": arn_complet[:60] + "...",
        "coeurs": nb_coeurs,
        "temps_seq": round(temps_seq, 6),
        "temps_par": round(temps_par, 6),
        "speedup": speedup
    }
    envoyer_msg(client, reponse)
    client.close()

if __name__ == '__main__':
    serveur = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    serveur.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
    serveur.bind(('', 50000))
    serveur.listen(5)
    print(f"Serveur BioSeq actif sur le port 50000 ({mp.cpu_count()} cœurs disponibles)...")
 #gestion Multi-Client
    while True:
        client, addr = serveur.accept()
        p = mp.Process(target=traiter_client, args=(client,))
        p.start()