# Gemeinsamer Axialdrift rettet das langsame Kreispaar nicht

Stand: 2026-12-11. Fortsetzung des
[Phasentests bei festen Zentren](fifo_coaxial_pair_phase_constraint_2026-12-11.md).
Dieselbe kontinuierliche, rauschfreie Regel mit zwei gesetzten
Schreibern, radialem Doppelgauss und schwachem gegenseitigem Lesen.
Kein Ziellauf und keine neue Dynamik.

**Ergebnis.** Ein kleiner Phasenversatz kann beide Koepfe
gemeinsam axial antreiben. Trotzdem gibt es nahe dem langsamen
Einzelkreis im schwach gekoppelten Vergleich kein gleichmaessig
driftendes Paar aus zwei starren, koaxialen Helices mit festem
Abstand und konstanter relativer Phase. Zugelassen sind verschiedene
Radien und ein frei bestimmbarer gemeinsamer Axialdrift. Der einzige Ast
in dieser Klasse ist das gleichphasige, bereits instabile
Kreispaar ohne Axialdrift.

## Praezise Reichweite

Fixiere den [Einzelkreis](fifo_free_circle_continuum_2026-12-03.md)
mit Radius $R>0$, hinreichend kleiner positiver Frequenz $\omega_0$
und seinen daraus bestimmten Modellparametern $g,b,\ell_r,\ell_a$.
Setze diese Parameter beim Hinzunehmen der Kreuzstaerke $\gamma g$
nicht neu. Gesucht sind exakte Bahnen

$$
x_{A,B}(t)=R_{A,B}e(\omega t\pm\theta/2)+(vt\pm D/2)e_3,
\qquad e(\phi)=(\cos\phi,\sin\phi,0),
$$

mit gemeinsamem $v,\omega$, konstantem $\theta$ und $D>0$.
Fuer jedes feste endliche Abstandsbudget $D_{\max}$ gilt
der Befund in einer Umgebung von
$(R_A,R_B,\omega,v)=(R,R,\omega_0,0)$ bei
$0<D\le D_{\max}$ fuer hinreichend kleine $\gamma>0$.
Erst wird $\omega_0$ gewaehlt, dann $\gamma$. Es wird
keine uniforme Schranke bei gleichzeitigem Grenzuebergang
und keine Aussage fuer Abstaende, die bei $\gamma\to0$
divergieren, behauptet.

## Was der Axialdrift ausgleichen kann

Verwende fuer jeden Kopf das Kraftresiduum
$\mathcal R_i=\dot x_i+g\nabla(K*\mu_i)(x_i)
+\gamma g\nabla(K*\mu_j)(x_i)$ in seinen eigenen
mitrotierenden Achsen. Setze $\bar R=(R_A+R_B)/2$,
$r_*=(R_A-R_B)/2$. Die zwei ebenen Mittelgleichungen,
eine Projektion der ebenen Differenz und der axiale
Mittelwert bestimmen $(\bar R,\omega,r_*,v)$ lokal:

- Die Mittelgleichungen haben bei $\gamma=0$ die invertierbare
  Radius-/Frequenz-Jacobi-Matrix des Einzelkreises.
- Projiziere die halbe ebene Differenz auf
  $a=\partial_R\mathcal F$ des ebenen Einzelresiduums
  $\mathcal F$. Die Ableitung nach $r_*$ ist dann
  $|a|^2>0$. Die Selbstterme in der Ebene sind gerade in $v$.
- Der axiale Mittelwert hat Ableitung
  $m_n=D_n'(0)>0$ nach $v$ am langsamen Einzelkreis.
  Sie folgt aus dem axialen Selbstresiduum
  $v[1+g\int_0^\infty e^{-s}s\,\varphi(d_i(s))\,ds]$,
  mit Eigenabstand $d_i(s)$.

Damit kann man diese vier Variablen glatt in
$(D,\theta,\gamma)$ aufloesen. Die Ausgangswerte bei
$\gamma=0$ sind fuer alle $D,\theta$ dieselben; der
Umkehrsatz gilt daher uniform auf dem kompakten
Abstands- und Phasenbereich fuer jedes feste $\omega_0$.
Insbesondere sind $r_*=O(\gamma)$ und $v=O(\gamma D)$.
Der zweite Faktor folgt exakt daraus, dass $v=0$
nach der Elimination sowohl bei $\gamma=0$ als auch
bei $D=0$ gilt: Liegen beide Helices auf derselben
axialen Hoehe, haben bei $v=0$ alle Kraftvektoren
keine axiale Komponente. Hier wird nur die uebliche
Reduktion auf die verbleibenden Gleichungen verwendet
([Krupa, relative Gleichgewichte](https://doi.org/10.1137/0521081));
die Kraftterme kommen aus unserer Regel.

Zwei Bedingungen bleiben uebrig:

1. **Axialer Abstand.** Die halbe axiale Differenz laesst
   sich nach der Elimination durch $\gamma D$ teilen.
   Die axiale Selbstdifferenz ist $O(vr_*)=O(\gamma^2D)$.
   Fuer $\gamma=0$ im geteilten Residuum bleibt
   $g[N_{\omega_0}(\theta)+N_{\omega_0}(-\theta)]/2$,
   mit dem $N$ aus dem [Axialtest](fifo_coaxial_pair_phase_constraint_2026-12-11.md).
2. **Relative Umlaufphase.** Projiziere die halbe ebene
   Differenz auf $L=(1,-a_r/a_t)$, orthogonal zur
   Radiusableitung $a=(a_r,a_t)$. Nach Division durch
   $\gamma$ bleibt bei null der direkte Kreuzkontrast
   $L C^-$ am Einzelkreis. Der gelockerte Radius
   traegt dort nur entlang $a$ bei. Ein axialer Drift
   wirkt auf die ebenen Selbstterme erst quadratisch und
   auf die Kreuzterme erst in Ordnung $\gamma v$.
   Er kann diesen fuehrenden Phasenkontrast nicht aufheben.

Die beiden geteilten Gleichungen haben glatte Fortsetzungen
bis $\gamma=0$; beim ersten Residuum auch bis $D=0$.
Die zweite ist ungerade in $\theta$: Austausch der beiden
Schreiber samt axialer Spiegelung sendet
$(\theta,r_*,v)$ auf $(-\theta,-r_*,-v)$.

## Abstand und Phase sind nicht zugleich ausgleichbar

Eine Nullstelle des fuehrenden Axialresiduums erzwingt
$D=O(\omega_0)$. Sonst ist der Kraftfaktor auf allen
abgetasteten Abstaenden strikt positiv, da
$D^2<-2\log b/(\ell_r-\ell_a)$ notwendig ist.
Weiter gilt $\theta=O(\omega_0)$ fuer die Hauptphase
$-\pi\le\theta\le\pi$: Das gerade Lagmittel unterscheidet
sich vom momentanen Kraftfaktor um $O(\omega_0^2)$
(Taylor mit dem zweiten Altersmoment, linearer Term
hebt sich weg). Bei bereits kleinem $D$ folgt daraus
$1-\cos\theta=O(\omega_0^2)$.

Schreibe $D=R\omega_0 d$, $\theta=\omega_0\tau$ und
$\Delta=\ell_r-\ell_a$. Die Kalibrierung des Einzelkreises
liefert $b=1-6\Delta R^2\omega_0^2+O(\omega_0^4)$ und
$g\sim(3\Delta R^2\omega_0^2)^{-1}$. Die mit $g$
multiplizierten Kraftfaktoren fuer die zwei Kreuzwinkel
$\omega_0(s\pm\tau)$ gehen gegen
$[(s\pm\tau)^2+d^2-12]/6$. Damit wird die axiale
Abstandsbedingung

$$
d^2+\tau^2=10+o(1).
$$

Multipliziere fuer die ebenen Komponenten mit
$R(1-\cos[\omega_0(s\pm\tau)],\sin[\omega_0(s\pm\tau)])$
und bilde die halbe Differenz. Die exponentiellen
Altersmomente ergeben

$$
\begin{aligned}
C^-_r/(R\omega_0^2\tau)&=(2\tau^2+d^2)/6+o(1),\\
C^-_t/(R\omega_0\tau)&=(\tau^2+d^2-6)/6+o(1).
\end{aligned}
$$

Die Quotienten gelten stetig auch bei $\tau=0$.
Die Entwicklungen sind uniform fuer beschraenkte $d,\tau$:
Die Taylorreste samt einer $\tau$-Ableitung werden nach
Skalierung durch Polynome in $s$ gegen $e^{-s}$ kontrolliert.
Ungeradheit erlaubt so die Division durch $\tau$ auch
beliebig nahe null. Aus $a_r/a_t\sim2\omega_0$ folgt auf
der axialen Nullmenge

$$
\frac{L C^-}{R\omega_0^2\tau}
=\frac{12-d^2}{6}+o(1)
=\frac{2+\tau^2}{6}+o(1)>0 .
$$

Damit scheitert jeder nichtnullige konstante Phasenversatz
auf dieser fuehrenden Nullmenge, auch einer kleiner als
$\omega_0$. Dies schliesst echte Loesungen fuer hinreichend
kleines $\gamma>0$ aus: Eine hypothetische Folge haette
wegen des beschraenkten $D$ einen Grenzpunkt auf dieser
axialen Nullmenge. Bei nichtnulliger Grenzphase
widerspricht das dem ebenen Kontrast, bei Grenzphase null
der glatten Fortsetzung des durch $\theta$ geteilten
Residuums. Bei $\theta=0$ erzwingt die Symmetrie
$v=r_*=0$. Der verbleibende nichtdegenerierte axiale
Nullpunkt ist der des [bekannten instabilen Paarastes](fifo_shared_read_circle_pair_2026-12-06.md).
Die [festen Quadraturen](../../tests/test_fifo_free_circle_continuum.py)
pruefen die Axial- und Phasenkoeffizienten; sie ersetzen
weder die uniforme Entwicklung noch das Existenzargument.

**Entscheidung.** Der momentane axiale Schub ist real;
er liefert im kontrollierten Regime keine starre
gemeinsame Schraubenbahn. Eine echte verbleibende
Alternative braucht zeitlich veraenderliche Phase oder
Form, nicht bloss einen freien konstanten Pitch.
Bei [umlaufenden Walking Droplets](https://doi.org/10.1103/PhysRevFluids.2.053601)
ist die zusaetzliche Aufprallphase ein physischer
Rueckwirkungskanal. Sie wurde hier weder eingefuehrt
noch aus dem FIFO abgeleitet. Die
[anschliessende langsame Dynamik](fifo_coaxial_slow_pair_flow_2026-12-11.md)
gibt Abstand und Phase frei und prueft, ob sie in
diesem Schnitt gemeinsam oszillieren koennen.
