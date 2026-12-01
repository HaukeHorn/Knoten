# Projektprioritaeten

Stand: 2026-12-01. Diese Seite enthaelt die einzige aktive
Arbeitsreihenfolge. Befunde und ihre Grenzen stehen im
[aktuellen Status](current_status.md) und im [Claim-Register](paper_claims.md).
Die [Forschungsroadmap](research_roadmap.md) haelt das langfristige Ziel fest:
eine gemeinsame Grundlage fuer Gravitation und Quantenmechanik.

Die bisherige Arbeitsfolge mit allen Detailbefunden bleibt im
[unveraenderlichen Archivstand](https://github.com/MemoryDynamics/Knoten/blob/bf7d69f833705a8da5986140f6439983d0d2c858/docs/status/project_priorities.md)
vollstaendig lesbar. Ihre Vorschlaege sind keine aktuellen
Auftraege oder Ausfuehrungsfreigaben.

## Eine Liste

1. **Die Bruecke vom Einzelknoten zu zwei Teilsystemen entscheiden.**
   Schleife und Schwerpunkt wurden am selben vorbereiteten L3-Zustand
   bereits gemeinsam geprueft: P2 sagt die registrierte schwache lokale
   Antwort voraus, verfehlt aber formal die urspruengliche Tail-Slope-Grenze.
   Die getrennte, nach P2 festgelegte P2-R-Pruefung stuetzt die laengere
   Relaxation fuer denselben Kandidaten. Der P2-Fail bleibt bestehen.
   P3 zeigt Formation aus einer endlichen registrierten Auswahl
   nichtkreisfoermiger Starts, mit vorgegebener Chiralitaet. Das ist
   keine generische Formation, kein stabiler 3D-Knoten und kein
   physischer Kraft-, Impuls- oder Massenport. Die Einzelbefunde
   werden nicht wiederholt, um die Paarfrage zu beantworten.

   Das erste offene Ergebnis ist eine in der Ausgangsregel begruendete
   Zuordnung zweier Teilsysteme mit getrennt praeparierbaren
   Observablen und einer konkreten Vorhersage, wie eine Aenderung bei A
   die Antwort von B beeinflusst. Zwei unabhaengige Kopien sind das
   Nullmodell. Lesen beide aus demselben Speicher, sind dessen Lese-,
   Schreib- und Rueckwirkungsregeln herzuleiten oder als neue Annahmen
   zu kennzeichnen. Die [Architekturentscheidung](architecture_decision.md)
   trennt diese Faelle. Zuerst eine Zuordnung oder ein begrenztes
   Hindernis angeben, nicht einen neuen Runner schreiben.

   Der [Ein-Schreiber-Test](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/fifo_single_writer_subsystems_2026-12-01.md)
   schliesst zwei gleichzeitige lokale Writes aus. Zeitlich
   gestaffelte Erneuerung bleibt nur bei hinreichender Retention
   offen. Zwei Dichtemaxima oder Antikorrelation allein erfuellen
   dieses Teilsystemkriterium nicht. Der
   [Praeparationstest](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/fifo_local_preparation_obstruction_2026-12-01.md)
   schliesst zudem starre relative Verschiebungen bei gleichem
   Schreibzeitplan aus. Ein Ein-Kopf-Kandidat muesste eine
   mitreagierende Uebergangsdynamik zeigen. Bei festem positivem
   Rauschen schliesst der [Persistenztest](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/fifo_pair_persistence_2026-12-01.md)
   auch mit beweglichen Regionen dauerhaft zwei getrennte Teilspuren
   mit festem Mindestgewicht aus. Eine endliche Paarantwort bleibt
   offen; kein weiterer Lauf ohne konkrete Lebensdauer-, Praeparations-
   und Quervorhersage im selben Zeitfenster. Der
   [lokale Signaltest](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/fifo_local_signal_2026-12-01.md)
   zeigt eine A-auf-B-Antwort ueber die Ankunft des Schreibers, auch
   ohne Memory-Kraft. Diesen Transport und einen bloss berechneten
   globalen Kernelwert nicht als eigenstaendige B-Antwort werten.

   Nur eine so begruendete Paarfrage kann danach einen vorab fixierten
   Zwei-Knoten-Test rechtfertigen: dieselbe Mikrodynamik, eine
   ausgeschaltete Querantwort als Kontrolle, Formtreue beider Knoten
   und ein deklariertes Bilanz-/Abbruchkriterium. Direkte oder
   retardierte Paarvergleiche mit eingesetztem Port duerfen dabei
   Referenzen sein, nicht der Nachweis seiner Herkunft. Wasserstoff
   bleibt der spaetere gemeinsame Zielbenchmark; QCD-/QFT-Vergleiche
   bleiben von Memory-Emergenz getrennt.

2. **Paper I unabhaengig abschliessen.**
   Die [technisch gepruefte Baseline](https://github.com/MemoryDynamics/Knoten/blob/bf7d69f833705a8da5986140f6439983d0d2c858/paper/paper_i/manuscript/README.md)
   berichtet beobachtungsgleiche lineare Relaxation. Sie benoetigt
   weder Paarwechselwirkung noch FIFO-Formation. Fuer eine PRE-Einreichung
   muss ein eigenstaendiger Beitrag gegen die nahe Literatur begruendet
   werden; die lineare Euler-Referenz ist nach Parameterzuordnung schon
   bei Aging enthalten. Zur fachlichen Sichtung steht zuerst der
   [nichtlineare Diffusionsgrenzwert](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/paper/paper_i/research/transport_scope_2026-12-01.md)
   vom leeren Start und bei wachsendem Horizont an. Kein
   Einreichungsentscheid ohne Beweis- und Beitragspruefung. Keine weiteren Radiuslaeufe,
   solange sie die Neuheitsfrage nicht entscheiden.

3. **Referenzarbeit begrenzen und nur entscheidende offene Gates oeffnen.**
   FIFO-Existenz, lokale Stabilitaet und endliche Formation bleiben
   ein eigenstaendiger Paper-Ast. G4 und G5 liefern begrenzte Befunde,
   keinen vollstaendigen Horizonttransfer. Rotor-, Feld- und
   Teilchenbenchmarks dokumentieren Vergleichsfaelle und Gegenbeispiele.
   Vertiefung nur, wenn sie eine konkrete Entscheidung aus 1 oder 2
   beeinflusst. Kein automatischer Versuch 4 und keine Uebertragung
   einer alten Lease.

## Freigabestand

Eingefroren bleiben `p4rs-anchor-scale-transfer-pass`,
`n0-noise-stability-window-bracketed-reviewed-pass` und
`p5d-mutual-center-design-identifiable`.
**P5-D Versuch 3 technisch inconclusive: Pipeline geschlossen**;
die **Attempt-3-Lease ist verbraucht**. Die spaetere
Infrastrukturkorrektur ist keine Paar-Evidenz. Ein etwaiger neuer Ziellauf
braucht ein eigenes, outcome-blindes Protokoll und ausdrueckliche Freigabe.
Die gueltigen negativen und unentschiedenen Ergebnisse bleiben bestehen.
