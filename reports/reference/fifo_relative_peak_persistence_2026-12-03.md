# Der relative Abstand ueberlebt im endlichen FIFO, aber nicht unbegrenzt

Stand: 2026-12-03. Anschluss an den
[stabilen relativen Ast](fifo_relative_peak_bifurcation_2026-12-03.md).
Analytische Lebensdauerschranken, keine Zielbahn und kein
Parameterscan.

## Ein wirklich endliches Fenster mit stabiler relativer Form

Fixiere einen Punkt des stabilen nichtgegenueberliegenden
Zwei-Maxima-Astes auf dem Ring, **mit festem Abstand von
beiden Bifurkationen**. Der eingefrorene Kopf hat dieselbe
positive periodische Gaussinnovation wie im
[Mittelungsmodell](fifo_slow_memory_averaging_2026-12-01.md).
Sei $\alpha$ der neu geschriebene Anteil, $q=1-\alpha$,
und $H$ die endliche gefuellte FIFO-Laenge. Die normierte
Spur $\widetilde\mu_n$ dient nur der Auswertung; der
Kopf liest die rohe Masse $1-q^H$.

Der Vergleich ist modulo gemeinsamer Rotation. Mit
$u_j=\int e^{-ijx}\,d\widetilde\mu$ ist

$$
J(\widetilde\mu)=\operatorname{Re}(u_1^2\overline{u_2})
$$

drehinvariant. Auf dem betrachteten Ast ist $J=-a b^2<0$
fuer $u_2=a>0$, $u_1=ib\ne0$ in seiner Spiegelphase.
Beim vorigen gegenueberliegenden Ast ist $u_1=0$.
Das Vorzeichen allein beweist bei beliebigen Spuren
keine zwei Maxima. Waehle deshalb einmal eine feste,
hinreichend schmale periodische Gaussglaettung nur fuer
den Readout. In einer hinreichend kleinen Umgebung der
Rotationsfamilie $\mathcal G$ bleiben dann genau zwei
nichtentartete Maxima, mit Abstand strikt von $\pi$
getrennt, $J$ strikt negativ und $|u_1|<1/2$.
Definiere den Erfolg durch diese festen Schranken,
den Austritt $\tau_\alpha$ in langsamer Zeit $n\alpha$.

**Ergebnis.** Es gibt positive Konstanten $c,C$ und eine
innere Umgebung von $\mathcal G$, sodass fuer hinreichend
kleines $\alpha$ und hinreichend kleines $q^H$ aus dieser
Umgebung gilt:

$$
\Pr(\tau_\alpha>e^{c/\alpha})\longrightarrow 1,qquad
E\tau_\alpha\le C e^{C/\alpha}.
$$

Insbesondere genuegt $q^{H(\alpha)}\to0$.
Gefuellte native Startfenster in der inneren Umgebung sind
etwa durch die fruehere
[Quantilpraeparation](fifo_two_peak_detection_2026-12-02.md)
erreichbar. Autonome Formation aus leeren oder beliebigen
Fenstern ist damit nicht gezeigt. Die Konstanten sind
nicht gleichmaessig bis zu einer der beiden Schwellen;
es wird weder eine praktische Lebensdauer noch ein
exakter Austrittsexponent behauptet.

## Warum die Form nicht mit der Phase verwechselt wird

Arbeite in $H^{-2}$ auf dem Ring, damit atomare wie glatte
Spuren dieselbe Norm besitzen. Feste Gaussglaettung ist
stetig nach $C^2$. Auf dem glatten kompakten
Rotationsorbit konvergiert sie bei kleiner werdender
Glaettungsbreite gleichmaessig gegen die Ausgangsdichten.
Nichtentartung, Abstand und kompakte Rotation liefern
darum die obige offene Erfolgsklasse. Ebenso sind die
beiden Fourierkoeffizienten stetige Readouts in $H^{-2}$.

Die Attraktion der gemittelten ODE uebertraegt sich
auf diese Norm: Der Ableitungsoperator der stationaeren
Kopfverteilung bildet $H^{-2}$ glaettend nach $C^2$ ab.
Denn der Kernel liest $H^{-2}$ stetig, die verschobene
Gaussdichte ist glatt und der masselose Resolvent des
eingefrorenen Kopfs ist gleichmaessig invertierbar.
Die ODE-Ableitung ist somit $-I$ plus ein kompakter
glaettender Operator. Jeder Eigen- und Hauptraum
abseits von $-1$ liegt bereits in $C^2$, wo die
[normale Stabilitaet](fifo_relative_peak_bifurcation_2026-12-03.md#der-verschobene-ast-ist-lokal-stabil)
geprueft wurde. Nur die Tangente der gemeinsamen
Rotation ist neutral.

Fuer eine feste Blockdauer $T_0$ gross genug kontrahiert
die linearisierte Flussabbildung auf dem stabilen Raum
mit Norm kleiner als $1/4$. Entwickelt man den Fluss
um einen naechsten Orbitpunkt, kann die tangentielle
lineare Komponente durch einen entsprechend gedrehten
Vergleichspunkt absorbiert werden; der verbleibende Rest
ist quadratisch im Abstand. Folglich bringt die ODE
eine hinreichend kleine innere Umgebung nach einem Block
in eine strikt kleinere zurueck. Innerhalb des Blocks
genuegt der Lipschitz-Fehler, um in der aeusseren
Erfolgsklasse zu bleiben. Kompaktheit bzw. Rotationssymmetrie
macht alle diese Schranken gleichmaessig in der Startphase.

## Ein bedingter Fehler pro Block, keine unabhaengigen Bloecke

Die periodisierte Gaussdichte hat eine von Kopf und Spur
unabhaengige Minorisierung $\beta m$, $\beta>0$.
Die in der
[endlichen Messaufloesung](fifo_two_peak_detection_2026-12-02.md)
verwendete Poisson-Zerlegung liefert fuer den Spurnormfehler
auf einem festen Block $[0,T_0]$ eine Schranke durch

$$
C_{T_0}\left[
\max_{k\le T_0/\alpha}
  \left\|\alpha\sum_{n<k}M_{n+1}\right\|_{H^{-2}}
+\alpha+q^H\right],
$$

wobei $M_{n+1}$ die Hilbert-wertigen Martingaldifferenzen
der Ablagen sind. Teleskoprest und Eulerfehler kosten
$O(\alpha)$; der native Altersrand und die Gain-Aenderung
durch die rohe Speichermasse kosten $O(q^H)$.
Jede Fourierkoordinate einer Martingaldifferenz ist
gleichmaessig beschraenkt, unabhaengig von der Frequenz:
Der zugehoerige Test $e^{-ijx}$ hat Betrag eins, und der
eingefrorene Resolvent kontrahiert modulo Konstanten
mit Faktor $1-\beta$. Somit ist der $H^{-2}$-Tail hinter
einer festen Frequenz $L$ auf dem ganzen Block
deterministisch hoechstens eine Konstante mal
$T_0(\sum_{|j|>L}(1+j^2)^{-2})^{1/2}$.

Waehle $L$ einmal fuer die vorab fixe Fehlertoleranz.
Auf den endlich vielen restlichen Real- und
Imaginaerteilen liefert die maximale
[Azuma-Schranke](https://doi.org/10.2748/tmj/1178243286)
per Vereinigungsabschaetzung einen bedingten
Blockfehler hoechstens $C_0 e^{-c_0/\alpha}$.
Die Schranke gilt uniform ueber Anfangskopf und
Altersaufteilung der vorhandenen Spur, bei gleichem
maximalem Altersrest. Die Blocklaenge kann auf
$\lfloor T_0/\alpha\rfloor$ Updates gerundet werden;
das kostet $O(\alpha)$ im Vergleich.
Ein gelungener Block bleibt in der Erfolgsklasse und
endet wieder in der inneren Umgebung. Fuer
$e^{c_0/(2\alpha)}$ solche Bloecke geht die
Wahrscheinlichkeit eines Fehlers gegen null, ohne
Unabhaengigkeit vorauszusetzen. Das gibt die untere
Lebensdauerschranke.

## Gegenkontrolle: Eine seltene Folge loescht die Form

Fixiere einen kleinen Ringbogen $I$ um $x_c$ mit
$|e^{-ix}-e^{-ix_c}|\le1/8$ dort. Bedingt auf jede
Vergangenheit hat der naechste Write in $I$
Wahrscheinlichkeit mindestens $s=\beta m(I)>0$.
Nach $k$ aufeinanderfolgenden solchen Writes ist der
normierte Rest der alten Punkte hoechstens
$q^k/(1-q^H)$; bei $k\ge H$ ist er null.
Waehle $k=\lceil c_1/\alpha\rceil$ mit festem
$c_1$ so gross, dass dieser Rest hoechstens $1/16$
ist, etwa bei $q^H\le1/2$.
Dann ist $|u_1|\ge1-1/8-2/16=3/4$.
Das verletzt die Erfolgsklasse **in jeder Rotation**.
Jeder $k$-Block hat bedingt Wahrscheinlichkeit
mindestens $s^k$ fuer so einen Austritt. Die
geometrische Schranke gibt $E\tau_\alpha\le\alpha k/s^k$
und fast sicheren endlichen Austritt fuer festes $\alpha$.

Die [festen Kontrollen](../../tests/test_fifo_relative_peak_persistence.py)
trennen die relative Fourierform von Rotation und
pruefen den FIFO-Altersrest beim Loeschblock.
[Borkars Lock-in-Argument](https://doi.org/10.1017/S0963548301004953)
ist die methodische Parallele fuer verrauschte
Approximationen einer attraktiven ODE. Hier werden
ein konstantes $\alpha$ pro Lauf, ein neutraler
Rotationsorbit und ein spezifischer Ausfallpfad
im nativen FIFO behandelt.

**Konsequenz.** Die relative Form ist im endlichen
FIFO eine metastabile Beobachtung, nicht nur eine
Loesung der gemittelten Gleichung. Sie ist weiterhin
ein gemeinsames Muster auf dem vorgegebenen Ring:
Die beiden Teile haben keinen eigenen Schreibkanal.
Die Rechnung liefert weder teilchenartige Autonomie
noch einen Transfer in den offenen Raum.
