#!/bin/bash

# 1. Definiere hier deinen Zielpfad (Directory)
# Beispiel: TARGET_DIR="/home/daniel_klasen/mein_projekt"
TARGET_DIR="/home/dk/Snakemake/My_Vitural_Breeding_Garden"

# 2. Prüfen, ob der Pfad eingegeben wurde
if [ "$TARGET_DIR" == "DEIN_PFAD_HIER" ]; then
    echo "Fehler: Bitte editiere die Datei und gib einen echten Pfad bei TARGET_DIR an."
    exit 1
fi

# 3. Den Zielordner erstellen, falls er nicht existiert
mkdir -p "$TARGET_DIR"

# 4. In das Verzeichnis wechseln
cd "$TARGET_DIR" || exit

# 5. Alle gewünschten Unterordner erstellen
echo "Erstelle Ordnerstruktur in: $TARGET_DIR"

mkdir -p Alignment envs FastQC logs MultiQC Plots_and_Tables Qualimap raw_data Ref_genom Scripts Trimmed_data variant_call_freebayes

echo "Fertig! Folgende Ordner wurden angelegt:"
ls -F
