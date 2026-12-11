# Drehantwort aus dem Gausskernel, aber keine reine Phasenschleife

Stand: 2026-12-11. Eingefrorene, vorbereitete Speicherfenster.
Keine neue Grunddynamik, keine native Paar- oder Zieltrajektorie.

Der [Zwei-Achsen-Test](fifo_4d_controlled_axes_2026-12-11.md) setzt
zwei schaltbare orthogonale Operationen voraus. Die vorhandene
skalare Gausskraft liefert immerhin zwei verschiedene **antisymmetrische
Reihenfolgeantworten** aus vorbereiteten Fenstern. Aber selbst bei
frei waehlbaren Fenstern und formal verfuegbaren Inversen koennen
zwei kleine Gradientenschritte keine nichttriviale orthogonale
Viererschleife ausfuehren. Ein Drehanteil allein besteht den Test nicht.

## Gleiche Kraft am Kopf, verschiedene Formantwort

Im euklidischen Vierkomponentenraum benutzen wir den vorhandenen
Gausskernel $K(x)=-\exp(-|x|^2/2)$ in Einheiten seiner Breite.
Der Kopf steht bei null. Vier alte Punkte liegen auf zwei
orthogonalen Achsen, paarweise auf entgegengesetzten Seiten.
Die Altersgewichte sind fest und positiv, nicht notwendig gleich.
Fuer ein Paar $+r u,-s u$ mit Einheitsvektor $u$ waehlt die
Kraftbalance

$$
w_+ r e^{-r^2/2}=w_- s e^{-s^2/2}=t .
$$

Auf $0\le r,s<1$ ist $r e^{-r^2/2}$ streng steigend.
Man kann daher $r$ und $s$ fuer jedes hinreichend kleine $t$
eindeutig bestimmen. Das Paar traegt neben einem isotropen Anteil
genau $-t(r+s)uu^{\mathsf T}$ zur Hesse-Matrix des Potentials
bei. Der Betrag $t(r+s)$ waechst stetig aus null. Beide Paare
koennen deshalb dieselbe kleine Staerke $\beta>0$ erhalten,
auch mit geometrischen FIFO-Altersgewichten.

Die drei Testfenster benutzen dieselben Radien und Gewichte,
nur andere Achsen. Sei $P_i$ der orthogonale Projektor auf
die jeweilige Ebene. Dann gilt am selben ruhenden Kopf

$$
\nabla\Phi_i(0)=0,\qquad
H_i=hI-\beta P_i,\qquad L_i=I-\eta H_i .
$$

Hier ist $L_i$ die lineare Kopfantwort mit **allen alten Punkten
festgehalten**. Eine mit dem Kopf mitbewegte Selbstablage
traegt dazu nichts bei. Fuer hinreichend kleines positives
$\eta$ sind alle $L_i$ symmetrisch positiv definit. Die Ebenen
sind aufgespannt durch

| Fenster | Zwei orthonormale Richtungen |
| --- | --- |
| $0$ | $e_1,\ e_3$ |
| $z$ | $(e_1+e_2)/\sqrt2,\ (e_3-e_4)/\sqrt2$ |
| $x$ | $(e_1+e_4)/\sqrt2,\ (e_3+e_2)/\sqrt2$ |

Damit folgt direkt aus den Projektoren

$$
L_0L_z-L_zL_0=\tfrac12\eta^2\beta^2J_z,\qquad
L_0L_x-L_xL_0=\tfrac12\eta^2\beta^2J_x .
$$

Das sind die konkreten $J_z,J_x$ der
[4D-Referenz](../../experiments/current/reference/fifo_4d_spin_projection.py),
aus derselben skalaren Abfrage und nicht als Kraftterm eingesetzt.
Beide Antworten sind vollrangig. Sie sind Differenzen zweier
Vorwaertsreihenfolgen, keine Drehoperationen, die einzeln auf den
vollen Speicher wirken. Insbesondere stellt die native Ablage
das naechste der drei vorbereiteten Fenster nicht zur Verfuegung.

## Warum zwei solche Gradientenschritte die Schleife nicht schliessen

Seien $A,B$ beliebige symmetrisch positiv definite Matrizen.
Die idealisierte Viererschleife ist

$$
C=ABA^{-1}B^{-1}=X X^{-\mathsf T},\qquad X=AB.
$$

Aus $C^{\mathsf T}C=I$ folgt $X^{\mathsf T}X=XX^{\mathsf T}$.
Zugleich ist $X$ aehnlich zur positiv definiten Matrix
$B^{1/2}AB^{1/2}$ und hat nur positive reelle Eigenwerte.
Eine reelle normale Matrix mit reellem Spektrum ist symmetrisch.
Somit ist $AB=BA$ und $C=I$. Insbesondere ist $C=-I$ ausgeschlossen.
Auch die nichtlineare Schleife aus zwei lokal invertierbaren
eingefrorenen Regeln kann um den gemeinsamen Fixpunkt nicht exakt
$x\mapsto -x$ sein: Ihre Ableitung dort waere gerade $C=-I$.
Zum Kontext mehrgliedriger Produkte siehe
[Ballantine, Products of positive definite matrices II](https://msp.org/pjm/1968/24-1/pjm-v24-n1-p.pdf).

**Konsequenz.** Zwei unterschiedlich geformte Speicherfenster
koennen im vorhandenen positionsbasierten Readout volle
4D-Drehrichtungen verraten. Dieselbe Rechnung schliesst aber
die naheliegende Realisierung des Phasengatters durch genau
zwei eingefrorene kleine Gradientenantworten und deren Inversen
aus. Sie sagt nichts gegen eine echte orthogonale Antwort des
vollstaendigen zeitlich entwickelten Speichers, gegen andere
Operationsfolgen oder gegen die orientierte Vektorkraft. Solche
Antworten muessen direkt an erreichbaren Praeparationen nachgewiesen
werden; eine aus den Daten nachtraeglich isolierte Rotation reicht
nicht. Auch eine orthogonale Antwort allein waere noch keine
komplementaere Quantenmessung.

Die [Festtests](../../tests/test_fifo_gradient_axis_response.py)
benutzen die archivierte Gauss-Hesse-Matrix mit vier geometrisch
gewichteten alten Punkten, ohne Bahnintegration.

Der [orientierte Gegenvergleich](fifo_oriented_axis_selection_2026-12-11.md)
findet orthogonale Kopfantworten fuer vorbereitete gerichtete
Historien. Er zeigt zugleich, warum dieselbe einzelne Ablagespur
nicht rasch zwischen den fertigen Antworten umschalten kann.
