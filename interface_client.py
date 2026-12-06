import streamlit as st
import socket
import pickle
import struct
import pandas as pd

def envoyer_msg(sock, obj):
    data = pickle.dumps(obj)
    sock.sendall(struct.pack('!Q', len(data)) + data)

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

st.set_page_config(page_title="BioSeq Distribué", layout="centered")
st.title("🧬 BioSeq — Analyse Génomique Distribuée")
st.write("Importez un fichier **FASTA (NCBI)** pour lancer l'analyse parallèle sur le serveur de calcul.")

fichier_upload = st.file_uploader("Choisir un fichier .fasta ou .fa", type=["fasta", "fa", "txt"])

if fichier_upload is not None:
    contenu = fichier_upload.read().decode("utf-8").splitlines()
    nom_gene = "Séquence inconnue"
    morceaux_seq = []

    for ligne in contenu:
        ligne = ligne.strip()
        if ligne.startswith(">"):
            nom_gene = ligne[1:]
        else:
            morceaux_seq.append("".join(b for b in ligne.upper() if b in "ATCG"))

    sequence = "".join(morceaux_seq)
    st.info(f"**Séquence détectée :** {nom_gene} ({len(sequence)} bases)")

    if st.button("Lancer l'analyse parallèle"):
        client = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
        client.connect(("127.0.0.1", 50000))
        envoyer_msg(client, (nom_gene, sequence))

        rep = recevoir_msg(client)
        client.close()

        st.success("Analyse terminée avec succès !")
        col1, col2, col3, col4 = st.columns(4)
        col1.metric("Longueur", f"{rep['longueur']} pb")
        col2.metric("Taux de GC", f"{rep['GC']} %")
        col3.metric("Codons ATG", rep["ATG"])
        col4.metric("Speedup", f"x{rep['speedup']}")

        st.subheader("Composition en nucléotides")
        df_bases = pd.DataFrame({
            "Base": ["Adénine (A)", "Thymine (T)", "Cytosine (C)", "Guanine (G)"],
            "Nombre": [rep["A"], rep["T"], rep["C"], rep["G"]]
        }).set_index("Base")
        st.bar_chart(df_bases)

        st.write(f"**Transcription ARN (extrait) :** `{rep['ARN']}`")
        st.write(f"**Temps séquentiel :** `{rep['temps_seq']} s` | **Temps parallèle ({rep['coeurs']} cœurs) :** `{rep['temps_par']} s`")

        df_export = pd.DataFrame([rep])
        csv = df_export.to_csv(index=False, sep=";").encode("utf-8")
        st.download_button("Télécharger le rapport (CSV)", data=csv, file_name="rapport_bioseq.csv", mime="text/csv")
        