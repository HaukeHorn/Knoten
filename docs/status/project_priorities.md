# Projektprioritaeten

Stand: 2026-12-12. Diese Seite enthaelt die einzige aktive
Arbeitsreihenfolge. Befunde und ihre Grenzen stehen im
[aktuellen Status](current_status.md) und im [Claim-Register](paper_claims.md).
Die [Forschungsroadmap](research_roadmap.md) haelt das langfristige Ziel fest:
eine gemeinsame Grundlage fuer Gravitation und Quantenmechanik.

Die bisherige Arbeitsfolge mit allen Detailbefunden bleibt im
[unveraenderlichen Archivstand](https://github.com/MemoryDynamics/Knoten/blob/bf7d69f833705a8da5986140f6439983d0d2c858/docs/status/project_priorities.md)
vollstaendig lesbar. Ihre Vorschlaege sind keine aktuellen
Auftraege oder Ausfuehrungsfreigaben.

## Arbeiten in Lernschritten

**Ein aktives Gate, ein Claim, eine Aenderung.** Vor dem Start stehen
im Gate: Claim und Geltungsbereich, kleinster nativer Vergleich,
genau eine neue Annahme oder Aenderung (oder keine bei einer
Validierung), Messgroesse, Gegenprobe, Grenze fuer Pass/Fail/unklar
und Abbruchbudget. Wenn kein Ausgang die naechste Entscheidung
aendert, bleibt das Gate zu. Ein Referenzmodell darf eine Kontrolle
liefern, aber keinen Lauf am Grundmodell ersetzen.

**Evidenz getrennt erfassen.** Ein Beweis gilt unter seinen Annahmen;
er bestaetigt noch nicht die Implementierung oder die Erreichbarkeit
seines Regimes. Neue dynamische Claims erst staerker einstufen, wenn
sie auch am unveraenderten nativen Update im deklarierten Regime
numerisch abgeglichen sind. Das ist noch keine empirische Bestaetigung
eines physikalischen Modells. Fixiere dazu Code-Stand, Parameter,
Rauschgesetz, Seeds, Messfenster, Toleranz und Fehlerauswertung vor
dem Lauf. Gemeinsame Zufallszahlen dienen dem gepaarten Vergleich;
unabhaengige Replikate bzw. zurueckgehaltene Seeds pruefen seine
Robustheit. Keine Auswahl guenstiger Seeds und kein Nachstellen der
Passgrenze. Zu wenig Praezision ist unklar, nicht negativ.

**Schritt, gelernt, naechster Schritt.** Beim Abschluss am Claim
genau einen Satz festhalten: Was wurde gelernt, was ist damit
ausgeschlossen oder offen, welche einzige Konsequenz folgt? Ein
technischer Abbruch lernt etwas ueber die Pipeline, nicht ueber die
Physik. Er bleibt sichtbar und reaktiviert keine verbrauchte Freigabe.
Nach etwa vier fachlich abgeschlossenen Gates (auch negative oder
fachlich unklare bei gueltigem Test) zuerst die Gates kuratieren:
Claim-Bezug und Aussagekraft pruefen, redundante oder ergebnisblinde
Folgeversuche streichen und erst dann das naechste Gate waehlen.
Technische Abbrueche zaehlen dabei nicht als fachliche Abschluesse.
Bei einem Widerspruch oder Richtungswechsel frueher kuratieren.
Der Zaehler fuer diese Runde startet bei **0/4**.

## Naechster Pruefpunkt

**[Gate I-TRANSPORT-01](../../reports/project/meta/preregistration/paper_i_critical_native_gate_2026-12-12.md), technischer Abbruch vor dem ersten Modellschritt:**
Den analytischen Paper-I-Uebergang im kleinsten nichttrivialen nativen Modell pruefen:
$d=1$, $H=2$, leerer Start, rein abstossender Gausskernel, exakt
kritische Kopplung. Messgroesse ist die normierte Ortsvarianz zu
vorab fixierten Zeiten $n\varepsilon/R$, verglichen mit der
analytischen Vorhersage. Erst die freie $\eta=0$-Varianz als
Nullkontrolle absichern; danach am unveraenderten Update den
kritischen Arm auswerten. Kein breiter Scan; ein laengerer Speicher
ist erst der naechste einzelne Schritt. Die dazugehoerigen Claims
und ihre Grenzen stehen im [Register](paper_claims.md#claim-register).
Ein beschreibbarer Ausgabeort ist vorgeprueft; ein erneuter Aufruf
braucht eine eigene Freigabe. Der fachliche Zaehler bleibt bei 0/4.

**Was wir aus den Umwegen behalten.** Eine Zwei-Peak-Spur ist noch
kein Paar: Der Ringbefund trennt Auslesekoordinaten, aber nicht die
lokale Erneuerung. Ein fehlerhafter P5-D-Ergebnisweg entscheidet
keine Physik. Die neuen Transportsaetze liefern konkrete
Vorhersagen, noch keine numerische Replikation im kritischen Regime.
Weitere analytische Verfeinerungen und Varianten von Feld- oder
Vektormodellen sind kein Ersatz fuer diesen ersten Abgleich.

## Eine Liste

Die folgenden Befunde und Aufgaben bleiben erhalten. Sie oeffnen
kein weiteres Gate neben dem oben genannten Pruefpunkt.

1. **Den Paartest als Grenze des bisherigen Ansatzes festhalten.**
   A und B muessen getrennt praeparierbar und ueber dasselbe Messfenster
   als Traeger erkennbar sein. Bei gleicher B-Praeparation muss die Regel
   eine A-auf-B-Antwort vorhersagen, die weder durch blosse Besuche des
   Schreibers noch durch eine einzige gemeinsame Musterkoordinate
   erklaert wird. Zwei unabhaengige Kopien und gleicher Transport ohne
   Memory-Kraft bleiben Kontrollen. Keine Forderung nach unbegrenzter
   Lebensdauer oder nach gleichzeitigem Schreiben in jedem Schritt.

   Der [alternierende Ein-Schreiber-FIFO](https://github.com/MemoryDynamics/Knoten/blob/42041d274989cce06af0b957cfa2c35f6d929a42/reports/reference/fifo_finite_alternating_pair_2026-12-03.md)
   liefert stabile Ortswechsel und eine kraftabhaengige B-Antwort gegen
   den Transportvergleich. Die bleibende Laengsantwort ist aber die
   Verschiebung der gemeinsamen Bahn; beide Orte bleiben Besuchsorte
   desselben Kopfes. Der [Ringkandidat](https://github.com/MemoryDynamics/Knoten/blob/42041d274989cce06af0b957cfa2c35f6d929a42/reports/reference/fifo_two_coordinate_ring_response_2026-12-03.md)
   hat tatsaechlich zwei lokal praeparierbare Antworten im Messfenster.
   Seine relative Koordinate relaxiert, was allein kein Ausschlussgrund
   waere. Aber die [Ankunftsverteilung des Kopfes](https://github.com/MemoryDynamics/Knoten/blob/42041d274989cce06af0b957cfa2c35f6d929a42/reports/reference/fifo_two_peak_detection_2026-12-02.md#ergebnis-fuer-endliches-fifo)
   bleibt der erklaerende Kanal, und der Traegertransfer aus dem
   vorgegebenen Ring ist nicht gezeigt. Der [freie 3D-Kreis](https://github.com/MemoryDynamics/Knoten/blob/42041d274989cce06af0b957cfa2c35f6d929a42/reports/reference/fifo_free_circle_continuum_2026-12-03.md)
   ist im rauschfreien Grenzfall ein strukturierter Einzeltraeger,
   keine Paarherleitung. Ein [geteiltes Readout](https://github.com/MemoryDynamics/Knoten/blob/42041d274989cce06af0b957cfa2c35f6d929a42/reports/reference/fifo_shared_read_circle_pair_2026-12-06.md)
   setzt den zweiten Schreiber und die Kreuzkopplung bereits ein.

   **Entscheidung:** Kein bisheriger Kandidat besteht alle Teile des
   Tests. Orts-, Rohspur- und Ringreadouts nicht weiter auf Paarbildung
   durchsuchen. Die [ausfuehrliche Befundkette](https://github.com/MemoryDynamics/Knoten/blob/42041d274989cce06af0b957cfa2c35f6d929a42/docs/status/project_priorities.md#eine-liste)
   bleibt erhalten. Das ist kein allgemeiner Ausschluss fuer nahe oder
   nichtlokale Traeger oder einen anders kontrollierten Grenzwert.
   Die [mobile Reichweitengrenze](../../reports/reference/fifo_mobile_pair_separation_2026-12-12.md)
   schliesst aber bei festen lokalen Readouts den weit getrennten
   Paargrenzfall auch fuer mitwandernde, nachtraeglich bestimmte Zentren aus.
   Wiederoeffnung nur mit einer konkret abgeleiteten zusaetzlichen
   Traegerkoordinate, deren Kopplung nicht durch die bisherigen
   Kontrollen erklaert wird. Zwei
   [selektiv auslesbare orientierte Anteile](../../reports/reference/fifo_oriented_local_addresses_2026-12-11.md)
   sind in einer vorbereiteten Spur moeglich. Ohne lokale Erneuerung
   belegt das keine eigenstaendigen Traeger, und die direkte
   Fernkopplung nimmt mit dem Abstand ab. Eine
   [exakte Vorhersage aller lokalen Writes](../../reports/reference/fifo_local_prediction_identifiability_2026-12-07.md)
   ist im verrauschten endlichen FIFO keine lokale Verdichtung:
   Sie benoetigt im Allgemeinen fast die gesamte Historie. Dieser
   Ausschluss trifft nicht approximative kollektive Variablen.
   Ein autonomes Feld, gemeinsames Schreiben
   oder ein postulierter dynamischer Kernel erfordert eine neue
   [Architekturentscheidung](architecture_decision.md). Der
   [Test auf raeumliche Vervielfachung](../../reports/reference/fifo_local_response_budget_2026-12-11.md)
   fordert dabei eine feste lokale Antwort auch bei wachsender
   Systemgroesse. Ein nur zeitlich wechselnder Kernel mit beschraenktem
   integriertem Kraftbudget kann das fuer eine feste Dichte lokaler
   Antworten nicht leisten. Als Referenz
   fuer echte Paarbindung durch gemeinsames Wellengedachtnis dienen
   [die Walking-Droplet-Experimente](https://journals.aps.org/prfluids/abstract/10.1103/PhysRevFluids.3.013604):
   Das physische, angetriebene Medium ist dort bereits vorhanden.
   Wasserstoff bleibt der spaetere Zielbenchmark; Referenztheorie und
   Emergenznachweis bleiben getrennt.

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
