# Der 4D-Achsentest mit einer Bell-Gegenprobe

Stand: 2026-12-12. Gesetzte Quantenreferenz und feste Matrixkontrollen,
keine native FIFO-Quantisierung und keine Richtungsentscheidung.

Der [Zwei-Achsen-Test](fifo_4d_controlled_axes_2026-12-11.md)
liefert den Zeugen $\mathcal W=\langle X_AZ_B\rangle+\langle Z_AX_B\rangle$.
Die Schranke $\mathcal W\le1$ setzt vertrauenswuerdige lokale
Pauli-Messungen voraus. Fuer beliebige klassische Antwortregeln
gilt sie nicht: Immer $+1$ auszugeben liefert bereits $\mathcal W=2$.
Mit vier getrennt waehlbaren Einstellungen laesst sich dieselbe
Kopplung stattdessen an der
[CHSH-Schranke](https://doi.org/10.1103/PhysRevLett.23.880) pruefen.

## Wie genau muessen die beiden Achsen sein?

Schreibe $J_u=\sum_j u_jJ_j$ fuer die archivierten reellen
Quaternionmatrizen und Einheitsachsen $u,v$. A und B kontrollieren
Speicheroperationen $U=\cos a\,I+\sin a\,J_u$ und
$V=\cos b\,I+\sin b\,J_v$. Die Winkel $a,b$ sind innen;
im 3D-Rahmen werden die Winkel verdoppelt. Die Viererschleife
laesst den Speicher in drei Zweigen unveraendert. Im Zweig
$11$ wirkt $C=UVU^{-1}V^{-1}$. Die Zweige bleiben im
Referenzmodell kohaerent.

Sei $\theta$ der Winkel zwischen $u$ und $v$. Konjugation mit $U$
dreht $v$ zu $v'$ um den doppelten Winkel (mit Vorzeichen gemaess
Generator-Konvention). Es gilt
$v'\cdot v=1-2\sin^2a\sin^2\theta$. Der skalare Anteil des
Kommutators ist deshalb

$$
\frac{C+C^{\mathsf T}}2=(1-2p)I,\qquad
p=\sin^2 a\,\sin^2 b\,\sin^2\theta .
$$

Starte A und B in $|++\rangle$ und unabhaengig vom Speicher.
Nach Ausspuren des Speichers bestimmt
$\operatorname{tr}(\rho_M C)$ den Ueberlapp des Zweigs $11$
mit den anderen Zweigen. Sein Realteil ist $1-2p$ fuer
jeden Speicherzustand $\rho_M$. Fuer reelle lokale
Messungen auf A und B ist die Ausgabe daher nicht von
der Mischung $(1-p)|++\rangle\langle++|+
p|\mathrm{CZ}\rangle\langle\mathrm{CZ}|$ zu unterscheiden,
mit $|\mathrm{CZ}\rangle=(|00\rangle+|01\rangle+
|10\rangle-|11\rangle)/2$. Fuer komplexe Messungen muss
die volle Ausgabe nicht diese Mischung sein.

## Vorab feste Einstellungen und die erreichbare Grenze

In der $X,Z$-Ebene hat die Korrelationsmatrix die Form

$$
T_{XZ}=\begin{pmatrix}1-p&p\\p&0\end{pmatrix}.
$$

Setze $A_0=X$, $A_1=Z$, $B_0=(Z+X)/\sqrt2$,
$B_1=(Z-X)/\sqrt2$, unabhaengig vom gewaehlten Achsenwinkel.
Fuer $S=E_{00}+E_{01}+E_{10}-E_{11}$ ergibt sich
$S_{\rm fest}=2\sqrt2\,p$. Fuer beliebige reelle
Projektivmessungen ist der Maximalwert

$$
S_{\max,XZ}=2\sqrt{(1-p)^2+2p^2}.
$$

Zum Beweis sind Summe und Differenz der beiden B-Richtungen
orthogonal. Fuer jede so bestimmte Orthonormalbasis $e,f$
laesst sich die CHSH-Summe durch Ausrichtung von A und Wahl
des B-Winkels auf $2\sqrt{\|Te\|^2+\|Tf\|^2}$ maximieren.
Dies ist der reelle Ebenenfall des
[Korrelationsmatrix-Kriteriums](https://doi.org/10.1016/0375-9601(95)00214-N).
Die feste Wahl verletzt die Schranke bei $p>1/\sqrt2$;
die optimierte reelle Wahl schon bei $p>2/3$.

Fuer $a=b=\pi/2$ (jeweils 180 Grad im Rahmen) folgt:

| Achsenwinkel $\theta$ | $p$ | $S_{\rm fest}$ |
| --- | ---: | ---: |
| 0 Grad | $0$ | $0$ |
| 60 Grad | $3/4$ | $3\sqrt2/2$ |
| 90 Grad | $1$ | $2\sqrt2$ |
| 120 Grad | $3/4$ | $3\sqrt2/2$ |

Die Gleichheit bei 60 und 120 Grad folgt aus $\sin^2\theta$.
Sie ist eine Kontrolle des Kommutatormodells, keine Aussage
ueber andere FIFO-Stoerexperimente oder beliebige Pulsfehler.
Die [Festtests](../../tests/test_fifo_4d_delayed_spin.py) bilden
die partiellen Speicherueberlappe direkt aus den 4D-Matrizen.

## Was ein nativer Kandidat tatsaechlich zeigen muesste

Die Quantenreferenz setzt Qubits, kontrollierte Achsen und
komplementaere Messungen bereits voraus. Fuer den nativen
Test duerfen die beiden Einstellungen erst **nach** der
gemeinsamen Praeparation und unabhaengig vom gemeinsamen
Speicher gezogen werden. Jede Seite muss je Versuch ein
Ergebnis liefern, ohne Zugriff auf die ferne Einstellung
oder deren Ergebnis. Keine Filterung nach Zweig, Besuch
oder erfolgreicher Detektion. Ein gemeinsames klassisches
Gedaechtnis vor der Wahl ist damit erlaubt, ein Austausch
von Messdaten danach nicht; fuer den vorhandenen
[begrenzten FIFO-Transport](fifo_bell_transport_budget_2026-12-06.md)
ist die moegliche Abweichung gesondert zu kontrollieren.

Ein Messwert fuer $\mathcal W$ oder das Vorzeichen einer
4D-Bahn reicht nicht fuer einen solchen CHSH-Test.
Umgekehrt wuerde eine CHSH-Verletzung unter den genannten
Bedingungen Bell-lokale Erklaerungen fuer dieses Protokoll
ausschliessen, noch nicht die Born-Regel, eine universelle
Materiekopplung oder Gravitation aus FIFO herleiten.
