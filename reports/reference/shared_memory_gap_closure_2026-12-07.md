# Statische Fernantwort und Traegerverlust beim Schliessen der Luecke

Stand: 2026-12-07. Analytischer Grenztest des
[rotierenden 3D-Referenzmodells](shared_memory_rotating_carrier_2026-12-06.md).
Kein neuer Kanal, kein Modelllauf und keine Ableitung von Gravitation.

**Ergebnis.** Die statische lineare Antwort des Mediums geht
beim Schliessen ihrer Luecke von abgeschirmter zu $1/r$-Antwort
ueber. In derselben Parameterfamilie gehen jedoch alle
einfrequent rotierenden Traeger verloren: Ihr Profil wird lokal
klein und raeumlich breit, waehrend Gesamtenergie und globale
Ladung divergieren. Das ist ein Ausschluss fuer diese
Referenzarchitektur und diesen Traegertyp, kein allgemeines No-go
fuer raeumlich verteiltes Memory.

## Derselbe Regler fuer Fernantwort und Traeger

Halte $g,h,\Omega,c>0$ und $k>3h^2/\Omega^2$ fest. Setze
$\delta=a-g^2/\Omega^2>0$. Eine kleine statische Testquelle
$j$ im $u$-Feld liefert nach linearer Elimination von $m$

$$
(-c^2\Delta+\delta)u=j,\qquad
G_\delta(r)=\frac{e^{-r\sqrt{\delta}/c}}{4\pi c^2 r}.
$$

Die Quelle ist ein Messinput, keine hergeleitete universelle
Kopplung an Traegheit oder Energie. Der Grenzfall $\delta=0$
betrifft die lineare Suszeptibilitaet, nicht automatisch die
nichtlineare Wirkung eines endlichen Traegers.

Fuer die gemeinsam rotierenden Profile sei $z=\omega^2$,
$D_z=\Omega^2-z$ und $z_*$ die untere lineare Spektralkante.
Mit der Notation des Referenzmodells gilt

$$
A_z=\delta-z\left(1+\frac{g^2}{\Omega^2 D_z}\right),\qquad
B_z=b-\frac{4gh}{D_z},\qquad C_z=k-\frac{3h^2}{D_z}.
$$

Damit ist $z_*\asymp\delta$ bei kleinen $\delta$. Um fuer
jedes $\delta>0$ innerhalb der bisherigen Klasse mit
positiver, statisch und niederfrequent abgeglichener
Sofortkontrolle zu bleiben, erlaube die fruehere Wahl

$$
4gh\,\rho(z_*)<b<\frac{4gh}{D_*},\qquad
\rho(z)=\Omega^{-2}+z\Omega^{-4},\qquad D_*=\Omega^2-z_* .
$$

Der Ausschluss gilt selbst mit dieser Nachfuehrung von $b$.
Fuer kleine $\delta$ bleibt $C_z$ bei $0\le z\le z_*$
gleichmaessig positiv. Es gibt keinen freien neuen
Anziehungsparameter am Endpunkt.

## Einfrequente Profile und ihre Skalen

Die Aussagen gelten auch fuer ein zweikomponentiges Profil
$f(x)$ mit raeumlich variierender interner Orientierung,
sofern beide Felder mit derselben Frequenz rotieren.
Nach Elimination der Speicheramplitude ist die Profilgleichung
$-c^2\Delta f+A_z f+B_z|f|^2 f+C_z|f|^4f=0$.
Schreibe $T=c^2\|\nabla f\|_2^2$, $M=\|f\|_2^2$,
$P_j=\|f\|_j^j$. Multiplikation mit $f$ und die
Raumskalierungsidentitaet in 3D geben

$$
A_z M+(B_z/4)P_4=0,\qquad
T+(3B_z/4)P_4+C_zP_6=0.
$$

Fuer $z_*\le z<\Omega^2$ sind $A_z\le0$ und $B_z<0$;
die erste Identitaet schliesst ein Profil aus. Fuer
$z>\Omega^2$ sind $B_z,C_z>0$, sodass die zweite genuegt.
Bei $z=\Omega^2$ erzwingt die Speichergleichung $f=0$ und
die Feldgleichung dann auch die verschwindende Speicheramplitude.
Im einzig verbleibenden Bereich $0<z<z_*$ muss $B_z<0$
gelten. Schreibe $b_+=-B_z>0$. Die Abgleichsbedingung ergibt

$$
b_+\le 4gh\left[D_*^{-1}-\rho(z_*)\right]=O(\delta^2).
$$

Die Virialidentitaet erfordert
$A_z C_z/b_+^2<3/16$: Andernfalls ist das rotierende
Potential $A_z|f|^2/2-b_+|f|^4/4+C_z|f|^6/6$
nichtnegativ und kann den Gradientenanteil in jener
Identitaet nicht ausgleichen. Das ist dieselbe
kubisch-quintische Schranke wie bei
[Killip, Oh, Pocovnicu und Visan, Lemma 2.1](https://arxiv.org/abs/1409.6734).
Folglich $A_z=O(\delta^4)$ und
$z_*-z\le A_z=O(\delta^4)$, da $-A'_z\ge1$.
Insbesondere bleibt $\omega^2\asymp\delta$.

Die lineare Abklinglaenge des Profils ist mindestens
von Ordnung $\delta^{-2}$, denn sie betraegt $c/\sqrt{A_z}$.
Die Amplitude erfuellt $|f|^2\le b_+/C_z=O(\delta^2)$
(Testen der Profilgleichung oberhalb dieser Schwelle).
Dieselbe Amplitudenordnung gilt fuer den Speicher.
Es verschwindet also selbst nach einer Translation jeder
auf eine feste Kernregion beschraenkte Feld-Readout.

Die globale Energiebilanz geht in die entgegengesetzte Richtung:
Aus der zweiten Identitaet und $P_4^2\le M P_6$ folgen
$P_4\le 3b_+M/(4C_z)$ und $T\lesssim b_+^2M/C_z$.
Die 3D-Gagliardo-Nirenberg-Schranke
$P_4\lesssim M^{1/2}T^{3/2}/c^3$ liefert zusammen mit
$T\le3b_+P_4/4$ die Gegenschranke $T\gtrsim c^6/(b_+^2M)$.
Folglich

$$
M\gtrsim c^3\sqrt{C_z}/b_+^2\gtrsim\delta^{-4},
\qquad |Q|\gtrsim\delta^{-7/2},\qquad E\gtrsim\delta^{-3}.
$$

Die letzten Schranken benutzen $|Q|=|\omega|(M+\|p\|_2^2)$
und die positive statische Energie, sodass die rotierende
kinetische Energie allein eine Untergrenze fuer $E$ ist.
Alle Konstanten sind bei kleinem $\delta$ unabhaengig
von der Profilfrequenz und der erlaubten Wahl von $b$.

## Der Endpunkt und seine Bedeutung

Bei $\delta=0$ erzwingt der Kontrollgrenzwert
$b=4gh/\Omega^2$. Fuer $0<z<\Omega^2$ sind dann
$A_z<0$ und $B_z<0$; die erste Identitaet schliesst
den rotierenden Traeger aus. Oberhalb der Speicherresonanz
gilt derselbe Ausschluss wie zuvor. Der statische Fall
$z=0$ hat nach Elimination nur Gradient und positives
sextisches Potential und kein nichttriviales lokalisiertes
Profil. Dass der lineare statische Test bei $\delta=0$
einen $1/r$-Term hat, rettet also den Traeger nicht.

**Konsequenz.** Den Traegerkanal einfach masselos zu
stimmen, ist fuer diese Klasse kein Weg zu Fernwirkung
zwischen endlichen Knoten. Ein anderer Spektralzweig fuer
die Fernantwort muesste gemeinsam mit den Traegern
begruendet werden; ihn einzusetzen waere noch keine
Herleitung. Nicht entschieden sind andere Frequenzansaetze,
andere Skalierungen der mikroskopischen Kopplungen und
ein kollektiver masseloser Modus in einem anderen Modell.
