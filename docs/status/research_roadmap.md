# Forschungsroadmap

Stand: 2026-11-21. Grobe, schrittweise zu verfeinernde Zielarchitektur.
Die Ausfuehrungsreihenfolge steht ausschliesslich in den
[Projektprioritaeten](project_priorities.md).

## Ziel und Status

Langfristige Forschungsfrage: Kann eine gemeinsame Mikrodynamik eine
effektive Beschreibung tragen, die sowohl Gravitation als auch die
Quantenfelder und Wechselwirkungen des Standardmodells reproduziert?
Das ist eine Hypothese des Programms, kein durch bisherige Ergebnisse
gestuetztes Erfolgsversprechen. Eine GUT im engeren Sinn betrifft die
Vereinigung der starken und elektroschwachen Wechselwirkungen; das Ziel
einschliesslich Gravitation geht darueber hinaus.

Der gepruefte skalare Zweig liefert eine klassische Relaxationsbaseline.
Der separate FIFO-Zweig liefert lokale Existenz- und Stabilitaetsbefunde
vorbereiteter Rotation. Weder Zweig etabliert derzeit Quantenmechanik,
relativistische Gravitation oder Standardmodellteilchen. Nahe Literatur
ist Ausgangswissen, kein Beleg fuer diese weitergehenden Verbindungen.

Als begrenzter Strukturkandidat fuer R2 ist inzwischen die
[altersmarkierte FIFO-Schleife mit Orientierungsrahmen](../reference/fifo_structure_candidate.md)
identifiziert. Ihre bedingte Konfigurationsraumtopologie ist nicht bereits
eine geschuetzte Ladung. Der erste begrenzte
[3D-Ankertest](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/dynamics/rotation/fifo_normal_anchor_attempt_1_2026-10-25/analysis.md)
zeigt starkes endliches Formwachstum bei schraegen/normalen Stoerungen;
die damalige Schur-Pruefung bleibt numerisch unentschieden. Der anschliessende
[Vorzeichenbeleg aus Archivkoeffizienten](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/dynamics/rotation/fifo_archived_normal_slope_2026-10-26/report.md)
beweist eine echte wachsende Normalformmode am H=1200-Kreis. Dieser
konkrete Kreis scheidet als linear stabiler 3D-Baustein aus; andere
Strukturtypen sind damit nicht ausgeschlossen. Diese Pruefung konkretisiert den
unveraenderten klassischen Pfad, ohne zusaetzliche Felder oder eine
Quantenregel als Ergebnis auszugeben.

## Stufen und Entscheidungspunkte

Der [Wasserstoff-Zielbenchmark](../reference/hydrogen_benchmark.md)
verbindet auf Autorenwunsch die bisher getrennten Fragestellungen an einem
gemeinsamen System: Zwei Strukturen, Traegheit/Massenverhaeltnis, Ladung,
Spin, magnetische Momente und atomare Bindung muessen eine konsistente
Beschreibung tragen. Groesse-zu-Masse und FIFO-zu-Spin sind Hypothesen,
keine Zuordnungen. Der Benchmark darf eine aeussere 3D-Beschreibung und
einen effektiven Protontraeger zunaechst voraussetzen; die innere
Knoten-/Memory-Dimension bleibt offen. Er behauptet dadurch weder
Dimensionsemergenz noch die Herleitung aller Teilchen. Der freie
Neutronenzerfall ist ein spaeterer gemeinsamer Test von Massen, Ladungen,
Spin und schwachem Uebergang, keine Voraussetzung der ersten Bindungsstufe.
Seine Bewertungsstufen sind keine zweite
Arbeitsreihenfolge oder Freigabe fuer neue Modellregeln/Ziellaeufe.

Die anschliessende Autorenentscheidung erlaubt ausdruecklich einen
[getrennten QCD-/QFT-Referenzzweig](../reference/matter_reference_contract.md).
Proton/Neutron sind mit Quarkstruktur zu untersuchen; ein effektiver
Protontraeger bleibt nur ein Zwischenvergleich. Die erste endliche
Zustandsalgebra-Kontrolle ist kein dynamisches QCD-Ergebnis. Ein
quantisiertes Elektronenfeld ist auf der Referenzseite Input; seine
moegliche Entsprechung in Feld-/FIFO-Zustaenden bleibt herzuleiten.
Die [raeumliche AL1-Referenz](../reference/nucleon_spatial_reference.md)
fixiert Operator und gemeinsame Nukleon-/Atomobservablen. Die einmaligen
gekoppelten Nukleon-/Delta-Laeufe bestehen inzwischen die endlichen
Konsistenzkriterien. Kontinuumskontrolle, physikalische Modellgueltigkeit
und atomarer Anschluss bleiben offen; grosse Geschwindigkeitsproxies
und der magnetische Fehlvergleich werden nicht durch Nachfit entfernt.
Dieser Anschluss ist ein Vergleichsmassstab, kein Emergenzmechanismus.

Die Stufen beschreiben Abhaengigkeiten, keine zugesicherte Erfolgsfolge.
Die Quanten-Machbarkeit wird bereits in R0 geprueft.

Zur Grenze R2/R3: Der [kritische Dichtevergleich](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/collective_fifo_screening_2026-11-21.md)
liefert bedingt eine statische 1/r-Fernantwort durch kollektive
Rueckkopplung kurzreichweitiger Gaussquellen. Dieselbe Mode zeigt
quartische Relaxation statt relativistischer Ausbreitung; H=1
reproduziert die statische Antwort. Der Dichteabschluss, die
Kritikalitaet und 3D sind vorausgesetzt. R2 und R3 bleiben offen.
Beim [gemittelten Ein-Schreiber-FIFO](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/fifo_single_writer_critical_impulse_2026-12-03.md)
entsteht ein $1/r$-Term auch ohne angenommenen Vielkopf-Abschluss,
aber nur im Zeitintegral eines linearen Impulses bei kritisch mit
dem Volumen skalierter Kopplung. Die Zeitantwort ist diffusiv;
eine dauerhafte Quelle oder ein nativer Grossraumgrenzwert folgen
daraus nicht.
Die dortige exakte stationaere Flussbilanz schliesst ausserdem
einen $1/r$-Dichteschwanz auch ohne Kugelsymmetrie aus, und bei
$u=O(1/r)$ auch den entsprechenden Potentialschwanz.
Die [Fluktuationsgrenze](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/critical_fifo_fluctuations_2026-11-21.md)
quantifiziert, warum diese kritische Analogie nicht ohne gleichmaessige
nichtlineare Kontrolle auf grosse 3D-Systeme uebertragen werden kann.
Im deterministischen Dichtevergleich schliesst die
[exakte Schalenbilanz](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/critical_fifo_stationary_tail_2026-11-21.md)
das linear vorhergesagte gemeinsame stationaere 1/r-Dichte- und
Potentialprofil bereits ohne Fluktuationen aus. Der lineare Pol ist
damit kein Kandidat fuer einen unveraenderten nichtlinearen Fernschluss.
Der [Bahnphasentest](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/memory_gravity_action_phase_2026-11-22.md)
trennt eine extensive Hoehenphase von den transienten Eigenmemory-
Beitraegen. Auch ein gemeinsamer statischer Pol genuegt nicht:
Zeitantwort und dieselbe Kopplung in mechanischer Beschleunigung
und quantenmechanischer Phase muessen getrennt kontrolliert werden.
Der [Zwei-Bahnqubit-Vergleich](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/retarded_scalar_two_probe_entanglement_2026-12-06.md)
fixiert zusaetzlich die gemischte Phase und den Kontrast fuer
eine Verschraenkungspruefung aus derselben Kopplung. Das
quantisierte skalare Feld ist Referenz, nicht aus FIFO gewonnen.
Der [Verzoegerungs- und Kontrasttest](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/fifo_gaussian_entanglement_threshold_2026-12-06.md)
zeigt im gesetzten quantisierten Einflussmodell, wann eine
geometrische Memory-Antwort bei minimalem weissem Phasenrauschen
verschraenken kann. Ein einzelner Lag reicht nicht; der positive
Mehrlagfall ist kein passives Medium ohne weitere Freiheitsgrade.
Die [passive Gegenprobe](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/fifo_passive_delay_entanglement_2026-12-06.md)
ergaenzt eine notwendige Eigenantwort und daraus festgelegtes
thermisches Rauschen. Die diskrete Kreuzverzoegerung hat
einen Preis im Kontrast, ist aber keine raeumliche Signallaufzeit.
Die [lokal relaxierende Welle](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/drude_scalar_force_entanglement_2026-12-06.md)
liefert als gesetzte 3D-Referenz einen echten Kausalrand,
statische Kraft und den Quantenzweigkontrast aus derselben
Antwort. Der zusaetzliche raeumliche Wellenteil und das
quantisierte Bad sind weiterhin keine FIFO-Ableitung.
Der [Gittertest am Positionsread](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/fifo_lattice_soft_mode_2026-12-06.md)
liefert raeumliche Rueckstellung, aber keine weiche Welle
aus stabilen ruhenden Einzellagen. Die Daempfungsgrenze
bleibt bei vorzeichenwechselnden Kreuzbloecken und
endlichem FIFO bei festen Parametern bestehen. Der
positive ungekappte Wellengrenzfall benoetigt eine
singulaere Abstimmung von Einzeldrift, Kopplung und Zeit.
Eine [frei gewaehlte Laufrichtung](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/fifo_moving_direction_modes_2026-12-06.md)
liefert ohne kritischen Stillstand eine langsame Mode. Im
mitbewegten Gittervergleich waechst die daraus folgende
Transversalwelle beim verzoegerten harmonischen Positionsread,
statt einen stabilen Ausbreitungskanal zu bilden.

| Stufe | Frage und gefordertes Ergebnis | Status / Entscheidungspunkt |
| --- | --- | --- |
| R0: Annahmen und Machbarkeit | Was ist eingebaut, was abgeleitet, was fehlt? Gemeinsame Matrix fuer Freiheitsgrade, Lokalitaet und Quantenfaehigkeit. | Begrenzter [Audit](../reference/foundation_feasibility.md) abgeschlossen: bedingte Grenzen und Gegenargumente dokumentiert, kein allgemeines Go oder No-go. |
| R1: Kontrolliertes Minimalmodell | Definierte Dynamik, reproduzierbare Observablen, bekannte Grenzfaelle und Grenzen. Nichtlineare Struktur von linearer Relaxation unterscheiden. | Paper 0/I liefern Teile; FIFO ergaenzt einen separaten nichtlinearen Ast. Publikationsneuheit und fundamentale Relevanz getrennt bewerten. |
| R2: Gemeinsame effektive Beschreibung | Langlebige Freiheitsgrade nach Symmetriereduktion; abgeleitete Bewegung, Kopplungen und Erhaltung bzw. Bilanzierung. Gueltigkeit unter Skalenwechsel testen. | Offen. [B1](../reference/operational_contract.md) spezifiziert die vorhandene klassische Quellenantwort; die physikalische Wahl oder Herleitung eines Mehrsystem-/Messgesetzes fehlt. Eine Erweiterung braucht eine Richtungsentscheidung. Ein erweiterter Zustand oder Fit allein ist keine geschlossene effektive Theorie. |
| R3: Relativistische und quantenmechanische Verbindungen | Gemeinsame Propagationsstruktur und Kontrolle eines bevorzugten Bezugsrahmens; separat eine konsistente Quanten-/Messbeschreibung mit nichtklassischen Korrelationen. | Beide Verbindungen offen und frueh auf Vertraeglichkeit zu pruefen. Ein Lichtkegel beweist weder Lorentz-Invarianz der ganzen Dynamik noch Quantisierung. |
| R4: Gravitation und Standardmodell | Gravitation: dynamische Geometrie, universelle Kopplung und kontrollierter Einstein-Grenzfall. Standardmodell: passende Eichstruktur, chirale Fermionen, Statistik und konsistente Wechselwirkungen. | Langfristige Ziele fuer II/III. Symmetrienamen oder attraktive Kraefte genuegen nicht. Klassische Gravitationstests brauchen nicht vorab eine vollstaendige Quantentheorie. |
| R5: Gemeinsame Physik und Vorhersagen | Beide Sektoren aus kompatiblen Annahmen und demselben Skalengrenzfall verbinden; unabhaengige quantitative Vorhersagen gegen Beobachtungen pruefen. | Noch keine belastbare Route. Widerspruechliche Annahmen zwischen II und III schliessen eine gemeinsame Herleitung aus, auch wenn Einzelanalogien funktionieren. |

## Rollen der Paper

- **Paper 0:** mathematische Definitionen und technische Voraussetzungen.
- **Paper I:** geprueftes Minimalmodell, Literaturvergleich, Baseline und
  Grenzen. Sein Nutzen setzt keine PRE-Annahme voraus; eine Einreichung
  braucht dennoch einen eigenstaendigen wissenschaftlichen Beitrag. Ein
  [hinreichender Moment-/Transportbereich](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/paper/paper_i/research/weak_noise_validity_2026-10-21.md)
  praezisiert R1, umfasst aber keine aktive archivierte Zelle. Eine
  [ergaenzende Mittelungsdarstellung](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/paper/paper_i/research/finite_memory_stationarity_2026-10-21.md)
  kontrolliert dort stationaere Momente asymptotisch bei festem endlichem
  Speicher, nicht den Transport oder praktisch nutzbare Fehlergrenzen.
  Keines dieser Resultate schliesst eine der Verbindungen R2--R5.
- **FIFO-Paper:** eigener nichtlinearer Ast mit getrennten Aussagen zu
  vorbereiteter Existenz, Stabilitaet, Horizonttransfer und Formation.
- **Paper-II-Programm:** effektive aeussere Raumdimension, Propagation und
  Kinematik; die eigentliche Gravitationsdynamik bleibt eine zusaetzliche
  offene Aufgabe. Die Zahl innerer Knotenzustaende ist keine Zahl
  beobachtbarer Raumrichtungen.
- **Paper-III-Programm:** Materie, Quantenstruktur und Wechselwirkungen,
  gebuendelt am Wasserstoff-Zielbenchmark. Masse, Ladung, Spin und Bindung
  brauchen eine gemeinsame Beschreibung; Quanten-Machbarkeit bleibt eine
  fruehe Voraussetzung. Quarkstruktur und Leptonzustand werden mit strikt
  getrennten Referenz- und Emergenzclaims untersucht.
  Neutron/Betazerfall folgt als Anschlusspruefung,
  nicht als beliebige Instabilitaetsdeutung. Der erste Artikel berichtet
  nur tatsaechlich erreichte, begrenzte Resultate; eine vollstaendige
  Standardmodell- oder Wasserstoffherleitung ist kein vorausgesetzter Claim.

Paper-Nummern legen keine starre Forschungsreihenfolge fest. II und III
muessen kompatible Annahmen und eine gemeinsame effektive Grundlage nutzen.
Ihre gemeinsame Schnittstelle ist die Abbildung innerer Zustaende auf
aeussere Positionen, Felder, Symmetriewirkungen und messbare Antworten.
Paper III darf eine deklarierte effektive 3D-Aussenbeschreibung fuer einen
begrenzten Vergleich verwenden, ohne auf die vollstaendige Herleitung in
II zu warten oder sie dadurch als bewiesen auszugeben.
Ob weitere Paper noetig sind, entscheidet der tatsaechliche Befund.

Der naechste Arbeitsabschnitt konkretisiert nur den ersten offenen
Uebergang. B1 fuehrt zur [Architekturentscheidung](architecture_decision.md); Paper I
bleibt daneben ein eigenstaendiger Publikationsstrang. Die spaeteren Stufen
bleiben grob, bis ein belastbares Ergebnis ihre Verfeinerung rechtfertigt.

## Leitplanken

Raum, euklidische Abstandsmessung, Update-Reihenfolge, Rauschgesetz und Kernel
sind im Minimalmodell Inputs. Eine effektive Geometrie muss gegen diese
Inputs abgegrenzt werden. Niedriger Rang in einem Fenster oder eine in 3D
kompakte Wolke beweist keine Dimensionsemergenz.

Exponentielles Gedaechtnis erzeugt allein keine harte kausale Schranke bei
direkter Fernkopplung. Gedaechtnis hebt auch Bell-/Clauser-Horne-Schranken
nicht automatisch auf: Unter lokaler Faktorisierung und messwahlunabhaengiger
Zustandsverteilung bleibt der erweiterte klassische Zustand beschraenkt.
Eine alternative Architektur muss ihre abweichenden Annahmen und
beobachtbare Signallokalitaet erklaeren. Das ist ein Pruefauftrag, kein
pauschaler Unmoeglichkeitssatz fuer alle denkbaren Erweiterungen.
Der [FIFO-Bell-Test mit Transportbudget](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/fifo_bell_transport_budget_2026-12-06.md)
quantifiziert die Abweichung von dieser Schranke bei seltenen
Besuchen und endlicher Gauss-Messgenauigkeit. Mit festem
Zeitfenster und wachsendem Abstand reicht der Vertrag nicht fuer
den Singulett-Score; eine native Quanten-Messregel folgt nicht.
Die [verkettete Gegenprobe](https://github.com/MemoryDynamics/Knoten/blob/codex/paper-i-finalization/reports/reference/fifo_singlet_chain_bound_2026-12-06.md)
schliesst die ideale Singulett-Statistik ueber alle Einstellungen
fuer dasselbe feste, endliche verrauschte Protokoll aus, auch
wenn eine einzelne CHSH-Ueberschreitung moeglich ist.

Fuer jeden konkretisierten Uebergang werden fuenf Punkte ergaenzt:
Inputannahmen, benoetigte Aussage, kleinster entscheidender Test oder Beweis,
Gegenbefund/Abbruchkriterium und naechste Entscheidung. Ein negatives
Ergebnis darf den Pfad beenden; es fuehrt nicht automatisch zu Parameter-
oder Modellanpassung. Neue Modellregeln und groessere Simulationsprogramme
gehen zur Richtungsentscheidung an den Autor. Bestehende Ausfuehrungssperren
bleiben bestehen.

## Pflege und Quellen

Nach jedem wissenschaftlichen Abschluss werden nur betroffene Stufen
aktualisiert: belegt, bedingt, offen oder im untersuchten Bereich widerlegt,
jeweils mit Evidenzlink und Geltungsbereich. Keine Prozentzahl fuer den
Fortschritt zur Weltformel und keine Termine fuer ungesicherte Durchbrueche.
Technische Reparaturen aendern den Forschungsstatus nicht.

Projektbasis: [Claim-Register](paper_claims.md),
[aktueller Stand](current_status.md),
[PRE-Neuheitsaudit](https://github.com/MemoryDynamics/Knoten/blob/b43fc11af4dcda82058a64e0d2e0e013c9aba585/paper/paper_i/research/pre_reassessment_2026-10-19.md).
Physikalische Referenzpunkte: [PDG: Grand Unified Theories](https://pdg.lbl.gov/2023/reviews/rpp2023-rev-guts.pdf),
[Clauser und Horne (1974)](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.10.526).
Diese Quellen belegen Anforderungen und Vergleichsrahmen, nicht die
Tragfaehigkeit unseres Ansatzes.
