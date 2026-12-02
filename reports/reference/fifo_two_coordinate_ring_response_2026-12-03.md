# Zwei getrennt praeparierbare Koordinaten auf dem Ring

Stand: 2026-12-03. Anschluss an die
[Formation der relativen Form](fifo_empty_to_relative_shape_2026-12-03.md).
Analytische Antwort am stabilen nichtgegenueberliegenden Ast;
kein neuer Kanal, kein Modellwechsel und keine Zieltrajektorie.

## Ein staerkerer Test als zwei sichtbare Maxima

Im abgeleiteten Ein-Schreiber-Modell gibt es ein Zeitfenster,
in dem zwei ausschliesslich lokal variierte Praeparationen
bei A und B zwei **unterscheidbare** lokale Antwortwerte
erzeugen. Die lineare Abbildung zwischen beiden Paaren
hat Rang zwei. Eine einzige gemeinsame Rotationsmode
wuerde zwar schon eine A-auf-B-Antwort liefern, aber nur
Rang eins.

Der Unterschied besteht zwischen einer bleibenden gemeinsamen
Verschiebung und einem langsam zurueckkehrenden relativen
Abstand. Das ergibt auf der langsamen Zeit einen
ueberdaempften Zwei-Koordinaten-Abschluss. Der Abstand
ist kein zweiter dauerhaft freier Parameter. Alle Groessen
bleiben Readouts derselben Spur auf dem vorgegebenen Ring.

## Zwei Spektralrichtungen mit kontrolliertem Rest

Verwende die staerker verrauschte Wahl $p_1=1/2$ aus der
[relativen Verzweigung](fifo_relative_peak_bifurcation_2026-12-03.md).
Fixiere zuerst ein kleines positives $\delta$ der ersten
Verzweigung. Dann waehle einen Punkt nur hinreichend wenig
hinter der zweiten (Positions-)Verzweigung. Im Folgenden
bleiben beide Parameter bei $\alpha\to0$ fest.
Sei $\rho_*$ die stabile verschobene Dichte in der
Spiegelphase $x\mapsto\pi-x$. Schreibe $J$ fuer die
Linearisierung von $\pi_\rho-\rho$ in $H^{-2}$ bei
dieser Dichte.

Neben der Rotation mit Eigenwert $0$ gibt es jetzt
einen einfachen negativen Eigenwert $-k$, der am
zweiten Uebergang gegen null geht. Die restlichen
normalen Eigenwerte bleiben fuer festes $\delta$
von der imaginaeren Achse getrennt. Das folgt aus
dem superkritischen einfachen Uebergang und der
[Kompakt-Glaettung der Linearisierung](fifo_relative_peak_persistence_2026-12-03.md#warum-die-form-nicht-mit-der-phase-verwechselt-wird).
Seien $v_c,v_r$ die rechten Moden und $\ell_c,\ell_r$
die biorthogonalen linken Tests in $H^2$. Auf dem
masselosen Raum hat man bei festem $\delta$

$$
e^{tJ}u=v_c\ell_c(u)+e^{-kt}v_r\ell_r(u)+E_tu,
\qquad \|E_t\|\le C e^{-g t},\quad g>0.
$$

Die Fehlerkonstanten koennen am zweiten Uebergang
fuer festes $\delta$ gleichmaessig gewaehlt werden.
Die beiden einfachen Projektoren bleiben auch bei
der Annaherung an den doppelten Nullwert getrennt:
Die Rotationsmode ist *ungerade* zur Spiegelung
$x\mapsto\pi-x$, die relative Mode *gerade*.
Auf dem gegenueberliegenden Grenzast trennt
zusaetzlich die Halbdrehung die beiden Raeume.
Im Grenzfall $\delta\downarrow0$ laufen daher
rechte wie linke Moden, bis auf positive
Normierung, gegen $\sin 2x$ und $\sin x$.
Die Projektoren hier sind die Riesz-Projektoren
jeweils im betreffenden Symmetrieunterraum:
In jedem dieser Raeume bleiben alle anderen
Eigenwerte am uniformen Doppelpunkt getrennt.
Die linken Tests konvergieren in $H^2$ und damit
in $C^1$, was fuer die lokalen Praeparationen genuegt.

## Lokale Eingriffe und lokale Messung

Waehle nichtnegative glatte Massenprofile $\psi_A,\psi_B$
an den beiden Maxima, in disjunkten kleinen Boegen.
$\psi_B(x)=\psi_A(\pi-x)$, und die Boegen koennen bei
kleinem Detuning nahe $0$ bzw. $\pi$ festgehalten werden.
Die beiden Einheiten der Praeparation sind
$\nu_i=-\psi_i' m$. Jede aendert nur ihren eigenen
Bogen und behaelt dessen Masse. Ein kleiner
beliebiger Vektor $(\zeta_A,\zeta_B)$ fuehrt zu
einer positiven Anfangsdichte
$\rho_*m+\zeta_A\nu_A+\zeta_B\nu_B$.

Die Messung geschieht mit $L_i(u)=\int -\chi_i'\,du$
und ebenfalls gespiegelten nichtnegativen schmalen
Profilen $\chi_i$. Das ist die lokale Steigung im
Mittel, keine Rekonstruktion einer globalen Phase
im Detektor. In der Grenzgeometrie nahe $0$ paaren
beide Eingriffe und Messungen nichttrivial mit
$\sin x$ und $\sin 2x$, weil ihre Ableitungen
auf dem kleinen A-Bogen strikt positiv sind.
Per Stetigkeit bleiben alle vier Paarungen bei
kleinem festem $\delta$ und nachfolgend kleinem
Detuning ungleich null.

Die Spiegelung vertauscht A und B und kehrt
die Orientierung von Ableitungseingriff und
-messung um. Deshalb gilt
$\ell_c(\nu_B)=\ell_c(\nu_A)$ und
$\ell_r(\nu_B)=-\ell_r(\nu_A)$.
Auch die beiden Messungen haben gleiche
Paarung mit $v_c$ und entgegengesetzte mit $v_r$.
Setze $G_c=L_A(v_c)\ell_c(\nu_A)>0$ und
$G_r=L_A(v_r)\ell_r(\nu_A)>0$, mit der
obigen Symmetriephase und kleinen Boegen.
Der Antwort-Jacobi von den beiden Praeparationen
zu den beiden Messwerten ist damit

$$
\begin{pmatrix}
G_c+G_r e^{-kt}&G_c-G_r e^{-kt}\\
G_c-G_r e^{-kt}&G_c+G_r e^{-kt}
\end{pmatrix}
+O(e^{-gt}).
$$

Seine zwei fuehrenden Singulaerwerte sind
$2G_c$ und $2G_r e^{-kt}$.
Waehle eine untere feste Zeitgrenze, ab der
der schnelle Rest klein genug ist. Fuer
hinreichend kleines Detuning liegt diese
unter $\log(2)/k$; bis zu dieser oberen
Zeitgrenze ist auch die relative Antwort
von null getrennt und der volle Jacobi
invertierbar. Der Zweikoordinatenabschluss
ist **kein** Ersatz der Mikrodynamik direkt
am Write-Zeitpunkt: Dort halten die schnellen
Moden das nicht angefasste B-Signal unveraendert.

## Dynamik und endliches FIFO

Auf den beiden projizierten Messkoordinaten
$x_A,x_B$ (Abweichungen vom gewaehlten
Gleichgewicht) lauten die linearen Gleichungen

$$
\dot x_A=-\tfrac{k}{2}(x_A-x_B),\qquad
\dot x_B= \tfrac{k}{2}(x_A-x_B).
$$

Das ist eine ueberdaempfte Relaxation, kein
Impuls- oder Krafterhaltungssatz. Ohne
relative Mode waeren beide lokalen
Praeparationen langfristig nur durch dieselbe
gemeinsame Verschiebung lesbar.

Die [gewichtete Quantilpraeparation](fifo_two_peak_detection_2026-12-02.md)
setzt die beiden Aenderungen in gefuellte native
Fenster um, ohne andere Altersmarken anzutasten
oder den Kopf zu verschieben. Fuer festes
Messfenster kostet der FIFO- und
Mittelungsfehler $O_P(\sqrt\alpha+q^H)$.
Die nichtlineare Abweichung vom Jacobi
ist $O(|\zeta|^2)$. Bei Kontrastamplitude
$\zeta\to0$ mit $\sqrt\alpha+q^H=o(\zeta)$
ist der Rang-zwei-Nachweis somit auch fuer
endliche Spuren eine falsifizierbare
Vorhersage. Die Gleichung ist nicht uniform
in einer gleichzeitigen Annaherung an
beide Schwellen oder auf unbegrenzte Zeiten.

[Moris Projektion auf kollektive Variablen](https://doi.org/10.1143/PTP.33.423)
ist die methodische Parallele zum Trennen schneller
und langsamer Antwortanteile. Hier kommt die
Zweikoordinaten-Gleichung aus isolierten Moden
des Ein-Schreiber-Abschlusses, nicht aus
einer eingesetzten Paarmechanik. Die
[festen Kontrollen](../../tests/test_fifo_two_coordinate_ring_response.py)
pruefen die lokalen Symmetrien und die Rangtrennung
gegen einen reinen gemeinsamen Phasenkanal.
