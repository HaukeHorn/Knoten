# Rotierende 3D-Traeger in einem gemeinsamen Memory: ein Referenztest

Stand: 2026-12-06. Klassische Vergleichsrechnung zur
[offenen Architekturentscheidung](shared_memory_carrier_decision_2026-12-06.md).
Kein neuer nativer Kernel, keine Simulation und keine Auswahl einer
neuen Mikrodynamik.

**Ergebnis.** Eine interne Rotation und lineare Memory-Kopplung allein
tragen im betrachteten Modell keine lokalisierten 3D-Profile. Eine
amplitudenabhaengige Kopplung kann dagegen eine lokalisierte rotierende
Loesung erzeugen, die in der statisch und niederfrequent abgeglichenen
Sofortkontrolle fehlt. Beide Felder, ihre gemeinsame Rotationssymmetrie
und die Kopplungsform sind Inputs. Gezeigt ist Existenz, nicht Stabilitaet
oder Paarwechselwirkung.

Die [Folgepruefung bei fester Ladung](shared_memory_rotating_carrier_stability_2026-12-06.md)
trennt ein energetisch koerzives Intervall von einer wachsenden
radialen Mode nahe der oberen Frequenzkante. Ein Paartest bleibt offen.
Der [Grenztest fuer statische Fernantwort](shared_memory_gap_closure_2026-12-07.md)
zeigt, dass beim Schliessen der Luecke keine endlichen rotierenden
Traeger dieses Typs erhalten bleiben.

## Ein Raum, eine lokale Energie, keine eingesetzte Paarenergie

Setze zwei reelle Zweikomponentenfelder $u,m$ auf $\mathbb R^3$.
Nur $u$ besitzt einen Raumgradienten. Beide haben kinetische
Energiedichte $|u_t|^2/2+|m_t|^2/2$. Mit $s=|u|$ ist die restliche
Energiedichte

$$
\frac{c^2}{2}|\nabla u|^2+\frac a2s^2+\frac b4s^4+
\frac{k}{6}s^6+\frac{\Omega^2}{2}|m|^2-
(g+h s^2)u\cdot m .
$$

Hier sind $a,b,c,\Omega,g>0$, $h,k\ge0$. Der Speicheroszillator
erfuellt $m_{tt}+\Omega^2 m=(g+h|u|^2)u$. Seine Elimination ergibt
die lokale retardierte Antwort mit Sinuskern und freier
Anfangsschwingung, keine stochastische Anregung. Gleichzeitige
Drehung beider Felder ist eine vorausgesetzte globale $SO(2)$-Symmetrie.
Sie liefert die erhaltene Zahl
$Q=\int(u\wedge u_t+m\wedge m_t)\,dx$, wobei
$v\wedge w=v_1 w_2-v_2 w_1$. Das ist die klassische Q-Ball-Idee nach
[Coleman](https://doi.org/10.1016/0550-3213(85)90286-X), keine
elektrische Ladung, Quantisierung oder topologische Invariante.

## Was die Rotation kann und was nicht

Fuer beide Felder verwende dieselbe interne Rotation
$e(t)=(\cos\omega t,\sin\omega t)$ und schreibe $u=f(x)e(t)$,
$m=p(x)e(t)$. Fuer $z=\omega^2\ne\Omega^2$ und $D=\Omega^2-z$ folgt
$p=(g+h f^2)f/D$. Elimination im rotierenden Funktional $E-\omega Q$
liefert die Profilgleichung

$$
-c^2\Delta f+A_z f+B_z f^3+C_z f^5=0,\quad
A_z=a-z-g^2/D,\quad B_z=b-4gh/D,\quad C_z=k-3h^2/D .
$$

Die Normierung folgt daraus, dass im Profilfunktional vom statischen
Potential erst $z(f^2+p^2)/2$ abgezogen und dann quadratisch in $p$
ergaenzt wird. Vorausgesetzt ist ein Nullvakuum am Rand und ein
endliches Energieprofil $f\in H^1(\mathbb R^3)$.

**Lineare Speicheranregung ($h=0$).** Multipliziere die Profilgleichung
mit $f$ und kombiniere die Identitaet mit der Raumskalierung in drei
Dimensionen. Es bleibt
$c^2\|\nabla f\|_2^2+(3b/4)\|f\|_4^4+k\|f\|_6^6=0$.
Der Massenterm faellt heraus. Da $k\ge0$, folgt $f=0$
unabhaengig von $A_z$.
Auch die Resonanz $z=\Omega^2$ erzeugt kein Schlupfloch: Die
Speichergleichung erzwingt $f=0$, und die $u$-Gleichung dann $p=0$.
Zwei Komponenten und eine Erhaltungsgroesse allein reichen nicht.

**Nichtlineare Speicheranregung ($h>0$).** Sei $a>g^2/\Omega^2$ und
$z_*$ die eindeutige Nullstelle von $A_z$ in $(0,\Omega^2)$
(die untere lineare Spektralkante bei Wellenzahl null). Setze
$D_*=\Omega^2-z_*$ und $\rho(z)=1/\Omega^2+z/\Omega^4$. Waehle

$$
4gh\,\rho(z_*)<b<4gh/D_*,\qquad k>3h^2/D_* .
$$

Dieses Intervall ist offen und nichtleer, weil
$1/D_*-\rho(z_*)=z_*^2/(\Omega^4D_*)>0$. Das volle statische
Potential ist nach quadratischer Ergaenzung nichtnegativ und hat
nur das Nullvakuum: $A_0,B_0,C_0>0$. Fuer $z<z_*$ nahe $z_*$ hat
die rotierende Gleichung dagegen $A_z>0$, $B_z<0$, $C_z>0$ und

$$
0<\frac{A_z C_z}{B_z^2}<\frac{3}{16}.
$$

Nach Raum- und Amplitudenskalierung ist das genau
$-\Delta F+\nu F-F^3+F^5=0$ mit $\nu=A_z C_z/B_z^2$.
[Killip, Oh, Pocovnicu und Visan, Satz 2.2](https://arxiv.org/abs/1409.6734)
liefern dafuer ein positives, exponentiell lokalisiertes Profil.
Nur der elliptische Existenzsatz wird verwendet, keine Aussage
ueber die Dynamik der Schroedinger-Gleichung. Mit dem rekonstruierten
$p$ besitzt die hiesige rotierende Loesung endliche Energie und
$Q=\omega\int(f^2+p^2)\,dx$. Ein fester algebraischer Kontrollpunkt
ist $\Omega^2=g=h=1,\ a=5/2,\ b=7,\ k=8,\ z=49/100$; dort ist
$z_*=1/2$ und $\nu=27108/184900<3/16$.

## Abgeglichene Kontrolle und das fehlende Bindeglied

Bei sofortiger Elimination setze $m_*(u)=(g+h|u|^2)u/\Omega^2$.
Die Kontrolle behaelt die statische Energie und die kinetische
Korrektur $|\partial_t m_*(u)|^2/2$. Fuer die rotierenden Profile
ersetzt das $1/D$ durch $\rho(z)$: genau dieselbe Nullfrequenzantwort
und derselbe quadratische Frequenzterm. Durch die obige Parameterwahl
sind ihre Profilkoeffizienten $A_z^{\rm sofort},B_z^{\rm sofort},
C_z^{\rm sofort}$ fuer $0\le z\le z_*$ strikt positiv. Multiplikation
mit $f$ schliesst in dem gesamten Vergleichsfenster ein nichttriviales
Profil aus. Das ist ein Kontrast zur kontrollierten Sofortantwort,
nicht zu jeder denkbaren anders gewaehlten lokalen Feldtheorie.

**Naechster Entscheidungstest, kein Laufauftrag.** Fuer einen
Traeger im physikalischen Sinn muss die periodische Loesung gegen
Formstoerungen und Ladungsverlust durch Abstrahlung geprueft werden.
Erst danach ist eine getrennte Praeparation und A-auf-B-Antwort sinnvoll.
Fuer den nativen Pfad ist die vorrangige Luecke die Herleitung sowohl
einer erhaltenen internen Groesse als auch der amplitudenabhaengigen
Rueckwirkung. Ein 4D-Umlauf oder ein vorzeichenwechselnder Kernel
allein zeigt keines von beidem. Der Vergleich liefert weder
Proton/Elektron noch Gravitation oder Quantenmechanik.
