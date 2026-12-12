# Warum die native Zweipunktbahn nicht langsam zu zwei Kreisen aufdreht

Stand: 2026-12-06. Ein-Schreiber-FIFO mit geometrischen
Altersgewichten, radialem skalarem Kernel und ohne Rauschen.
Anschluss an das [endliche Zweipunktpaar](fifo_finite_alternating_pair_2026-12-03.md)
und den [geteilten Readout als Vergleich](fifo_shared_read_circle_pair_2026-12-06.md).
Kein zweiter Schreiber und keine simulierte Zielbahn.

**Ergebnis.** Im nativen Modell kann die alternierende
Zweipunktbahn nicht durch eine beliebig langsame starre Drehung
der Verbindungsachse in zwei gleich grosse koaxiale Kreise
uebergehen. Die axiale, tangentiale und radiale Bilanz sind
in diesem Grenzfall unvereinbar. Das gilt fuer jeden
endlichen Horizont und fuer ungekappte geometrische Gewichte.

## Das Spektrum zeigt, wo man den Uebergang erwarten koennte

Beim ungekappten geometrischen Speicher ist
$w_j=(1-q)q^j$, $0<q<1$. Auf einer Zweipunktbahn mit Abstand
$r$ seien $E=\eta\phi(0)\sum_{j>0,\,j\,\mathrm{gerade}}w_j$
und $h$ die Summe der ungeraden Hesse-Koeffizienten
in der betrachteten Richtung. Die Kraft schreibe sich als
$\nabla K(d)=\phi(|d|^2)d$. Quer ist $h=1$ durch die
Zweipunktbilanz, laengs ist bei rein attraktivem Gauss
$h=1-r^2/s^2$ fuer Kernelbreite $s$.

Die Paritaeten liefern, mit $z=\lambda^{-1}$, nach
Abspaltung der Translation den geometrischen Ausdruck

$$
Q(z)=1+\sum_{j\ge1}c_j(z+\cdots+z^j)
    =\frac{1+(h+E)z+[E+(h-1)q^2]z^2}{1-q^2z^2}.
$$

Fuer $|\lambda|\ge1$ verdeckt der Nenner keine Nullstelle.
Quer faktorisiert der Zaehler in $(1+z)(1+Ez)$.
Der erste Faktor ist die starre Orientierung des
Zweipunktpaares, der zweite eine weitere Transversalmode.
Kalibriere den rein attraktiven Vergleich auf $r=s$. Dann
ist $E=q e^{1/2}$ und laengs $h=0$. Das Laengspolynom
$\lambda^2+E\lambda+E-q^2$ hat fuer $E\le1$ beide
Wurzeln strikt im Einheitskreis: $0<E-q^2<1$ und die
Werte bei $1$ und $-1$ sind positiv. Bei $q=e^{-1/2}$
trifft der querliegende Formfaktor $-E$ auf die
Orientierungswurzel $-1$; fuer groesseres $q$ waechst er.
Die Kollision legt eine langsam drehende Achse als
Hypothese nahe, beweist sie aber nicht. Zur allgemeinen
Rolle raumzeitlicher Symmetrien bei solchen Uebergaengen
siehe [Lamb, Melbourne und Wulff](https://doi.org/10.1016/S0022-0396(03)00019-6).

## Drei exakte Bilanzen fuer eine Zwei-Kreis-Bahn

Die Kandidatenform sei

$$
x_n=(R\cos(n(\pi+\delta)),R\sin(n(\pi+\delta)),
       (-1)^nD/2),\qquad R,D>0 .
$$

Dann durchlaufen gerade und ungerade Writes zwei gleiche
Kreise auf getrennten Hoehen. Setze
$c_j=\eta w_j\phi(|x_n-x_{n-j}|^2)$, unabhaengig von $n$.
Die axiale Gleichung und die beiden ebenen Komponenten
verlangen

$$
\begin{aligned}
\sum_{j\,\mathrm{ungerade}}c_j&=1,\\
\sin\delta&=\sum_{j\,\mathrm{gerade}}c_j\sin(j\delta)
              -\sum_{j\,\mathrm{ungerade}}c_j\sin(j\delta),\\
1-\cos\delta&=\sum_{j\,\mathrm{ungerade}}c_j[1-\cos(j\delta)]
              -\sum_{j\,\mathrm{gerade}}c_j[1-\cos(j\delta)].
\end{aligned}
$$

Betrachte eine etwaige Folge solcher Loesungen mit
$\delta\ne0$ und $\delta\to0$. Radius, Abstand und Gain
sollen endlich konvergieren, der radiale Kraftfaktor auf
dem betroffenen beschraenkten Abstandsbereich gleichmaessig,
und $q$ gegen einen Wert in $(0,1)$. Beim
ungekappten Speicher dominiert der exponentielle Altersabfall
auch nach der Teilung durch $\sin\delta$ bzw. $1-\cos\delta$;
die Quotienten sind fuer kleine $\delta$ durch Konstanten
mal $j$ bzw. $j^2$ beschraenkt.

Im Grenzwert haben alle ungeraden Alter denselben
Kraftfaktor, weil ihr Abstandquadrat $D^2+4R^2$ ist.
Alle geraden Alter haben Abstand null. Die ungeraden
Grenzkoeffizienten sind deshalb eine Wahrscheinlichkeitsmasse.
Seien $m_1,m_2$ ihr erstes und zweites Altersmoment.
Die beiden ebenen Gleichungen verlangen nun fuer die
geraden Grenzkoeffizienten

$$
\sum_{j\,\mathrm{gerade}} j c_j=1+m_1,\qquad
m_2-\sum_{j\,\mathrm{gerade}} j^2 c_j=1 .
$$

- **Ungerades $H$ oder ungekappter Speicher:** Jedes positive
  gerade Alter ist ein ungerades plus eins, mit Gewichten
  proportional zueinander. Die erste Momentgleichung
  erzwingt Proportionalitaetsfaktor eins. Die linke Seite der
  zweiten Gleichung ist dann $-1-2m_1$, nicht eins.
- **Gerades $H\ge4$:** Jedes positive gerade Alter ist ein
  ungerades minus eins. Das ueberzaehlige Alter eins
  traegt zu beiden verschobenen Momenten null bei.
  Die erste Gleichung setzt den Faktor auf
  $(1+m_1)/(m_1-1)$. Die linke Seite der zweiten Gleichung
  ist dann $1-2(m_2-m_1^2)/(m_1-1)<1$, weil es mindestens
  zwei positive ungerade Gewichte gibt.
- **$H=2$:** Ohne positives gerades Alter scheitert bereits
  die erste Momentgleichung.

Somit kann die hypothetische Familie in dieser Symmetrieklasse
nicht entstehen. Die Kollision im Spektrum liefert keine
fehlende Kraftbilanz. Nicht betroffen sind endliche
Drehwinkel abseits dieses Grenzfalls, ungleiche Kreise,
variable Phasenabstaende, nichtstarre Umlaeufe oder ein
gleichzeitiger singulaerer Grenzfall $q\to1$. Die
[festen Kontrollen](../../tests/test_fifo_native_coaxial_branch.py)
pruefen den geometrischen Spektralfaktor und die
Altersmoment-Identitaeten. Das Hindernis ist eine analytische
Existenzaussage, keine numerische Stabilitaetsempfehlung.
