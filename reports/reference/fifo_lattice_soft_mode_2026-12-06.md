# Raeumliche Rueckstellung aus Memory-Reads, aber keine weiche Welle

Stand: 2026-12-06. Bedingter **Mehrschreiber-Vergleich**, keine
neue native Modellregel oder Zieltrajektorie. Erweitert die
[Paar-Center-Gleichung](../../docs/reference/memory_pair_reduction.md)
auf ein Gitter und prueft den Anschluss an die
[kausale Wellenreferenz](drude_scalar_force_entanglement_2026-12-06.md).

**Ergebnis.** Auf vorgegebenen Gitterlagen erzeugen reziproke
Memory-Reads eine raeumliche Rueckstellung. Bei stabilen
Einzellagen und stabilem Gitter bleibt die langsame
Translationsmode bei festen Parametern dennoch
relaxierend, nicht wellenfoermig.
Der Ausschluss haengt weder vom Vorzeichen jeder einzelnen
Kopplung noch von der Gleichheit der Antwort in allen
Raumrichtungen ab. Er gilt auch fuer den endlichen FIFO.

## Das, was vorausgesetzt und linearisiert wird

Setze identische ruhende Schreiber auf ein Bravais-Gitter
und erlaube den reziproken Kreuzread des bestehenden
Paartyps zwischen den Schreibern. Die stationaere Lage
kann bei radialem Kernel durch Paarung der entgegengesetzten
Gittervektoren kraftfrei sein. Die Gitterstruktur und die
mehreren Schreiber sind Inputs, keine Formation aus einem
einzigen FIFO-Kopf.

$u_{i,n}$ sei die kleine Kopfverschiebung am Gitterort i
und $c_{i,n}=\sum_{j\ge0}p_j u_{i,n-j}$ ihr gespeichertes
Mittel mit normierten Altersgewichten $p_j\ge0$.
Die Summe ist endlich oder exponentiell konvergent.
Kraftgain und gesamte Speichermasse sind in den reellen
symmetrischen Koeffizienten absorbiert. Sei $A$ die
Einzelkruemmung, $B_r=B_{-r}$ der Kreuz-Hesseblock fuer
Gitterversatz $r\ne0$ und $B=\sum_{r\ne0}B_r$.
Das native Lesen am aktuellen Kopf, dann Schreiben,
ergibt die Linearisierung

$$
u_{i,n+1}=u_{i,n}-A(u_{i,n}-c_{i,n})
                   -\sum_{r\ne0} B_r(u_{i,n}-c_{i+r,n}).
$$

Die $B_r$ sind absolut summierbar und duerfen beide
Kraftvorzeichen haben. Ein endliches zweites Ortsmoment
reicht fuer die Langwellenentwicklung, bei Gausskernen
ist es endlich. Eine neue lokale Feldgleichung ist
nicht eingesetzt.

## Warum die Langwelle gedaempft bleibt

Fuer eine Gittermode mit Wellenvektor $k$ und
Schrittmultiplikator $z$ setze

$$
W(z)=\sum_j p_j z^{-j},\qquad
L(k)=\sum_{r\ne0}B_r[1-\cos(k\cdot r)],\qquad
D=A+B .
$$

Der charakteristische Block lautet

$$
F(z,k)=(z-1)I+(1-W(z))D+W(z)L(k).
$$

$L(k)$ ist die statische Rueckstellung und
$L(k)=O(|k|^2)$. Bei einer negativen Eigenrichtung von
$L(k)=F(1,k)$ besitzt $F(z,k)$ fuer reelles $z>1$
eine Nullstelle: Der kleinste Eigenwert ist zunaechst
negativ und bei grossem z positiv. Eine stabile
Gitterlage verlangt also $L(k)\succeq0$ fuer jedes k.
Das Mittel von $L(k)$ ueber die Brillouin-Zone ist
$B$, weil jede nichtkonstante Gitterphase mittelt zu
null. Folglich ist $B\succeq0$, selbst wenn einzelne
Kreuz-Hessebloecke negativ sind. Auf einer Nullrichtung
dieses Mittels verschwindet die Rueckstellung in allen
Moden, aufgrund der Positivitaet und Stetigkeit von L.

Schreibe $m_1=\sum_j j p_j$. Fuer den isolierten
Schreiber ist die Ableitung des Translationspols
$I+m_1 A$. In einer Eigenrichtung von A wuerde ein
negativer Wert erneut einen Multiplikator $z>1$
erzwingen; null waere ein mehrfacher Einheitsfaktor,
kein normal kontrahierender Einzeltraeger. Damit gilt
bei stabilen Einzellagen

$$
M=\partial_z F(1,0)=I+m_1(A+B)
\succeq I+m_1 A\succ0 .
$$

Die langsamen Faktoren sind deshalb
$z(k)=1-\lambda_\ell(M^{-1/2}L(k)M^{-1/2})+O(\|L(k)\|^2)$,
mit reellen nichtnegativen Eigenwerten $\lambda_\ell$.
Sie bleiben fuer kleines k reell: Auf dem reellen
Intervall nahe eins ist $\partial_z F$ positiv
definit; die geordneten Eigenwerte von F kreuzen
null monoton. Alle Nullstellen, die bei $k=0$ aus
der Translation stammen, sind dadurch erfasst.
Bei nichtentarteter Rueckstellung ist die fuehrende
Abweichung proportional $-|k|^2$, ohne den
fuer eine weiche Welle noetigen Imaginaerteil
der Ordnung $|k|$. Die statische Inverse kann
trotzdem einen $1/k^2$-Pol und in der passenden
3D-Naeherung ein Langstreckenprofil besitzen.
Die diffusive Langzeitskala gedaempfter Wellen selbst
ist bekannt, vgl. [Joly und Royer](https://doi.org/10.2969/jmsj/77667766);
hier folgt die nicht wegkoppelbare Daempfung aus
der gemeinsamen Memory-Lese-/Schreibstruktur.

## Der Versuch, die Daempfung auf null zu setzen

Im isotropen, ungekappten geometrischen Fall
$p_j=\alpha q^j$, $q=1-\alpha$, sei $D=d I$.
Die exakte Center-Gleichung hat die beiden Faktoren
aus

$$
z^2-[1+p-\alpha\ell(k)]z+p=0,
\qquad p=q(1-d),
$$

mit $\ell(k)$ einer Eigensteifigkeit von L.
Bei $p=1$ ergibt sich fuer kleine positive
$\ell$ formal eine Welle mit Phase proportional
$\sqrt{\ell}$. Dazu muss aber eine Nullrichtung von
M erzwungen werden. Bei nichtverschwindender positiver
Gittersteifigkeit liegt der isolierte Kopf an diesem
Punkt bereits jenseits seiner Stabilitaetsgrenze.

Ein harter endlicher Horizont bewahrt die formale
Welle nicht notwendig. Bei $H=2$, $p_1=m_1>0$, und
der kritischen Wahl $d=-1/m_1$ hat das passende
Polynom nach Multiplikation mit z das Wurzelprodukt
$-(d-\ell)m_1=1+m_1\ell$. Bei jeder positiven
Steifigkeit ist mindestens ein Faktor instabil.
Dies ist eine Gegenprobe, keine Aussage ueber alle
endlichen kritischen Faelle.

## Ein kontrollierter, aber singulaerer Wellengrenzfall

Es gibt einen enger definierten Ausweg im **ungekappten**
Vergleich. Auf einem kubischen Gitter mit Maschenweite
$\varepsilon$ und $d_s$ Raumrichtungen setze die
Nachbar-Hessebloecke auf $\kappa\varepsilon^2 I$ und
alle anderen auf null.
Die Altersparameter $\alpha,q$ bleiben fest. Waehle
den isolierten Relaxationsfaktor auf
$p_0=q(1-a)=1-d_0\varepsilon^2$ mit $d_0>0$.
Jede hinreichend kleine endliche Zelle ist isoliert
noch stabil, aber nicht mit gleichmaessigem Abstand
von der kritischen Grenze. Im Verbund gilt

$$
p=1-(d_0+2d_s q\kappa)\varepsilon^2,\qquad
\ell(k)=2\kappa\varepsilon^2\sum_{j=1}^{d_s}
(1-\cos(\varepsilon k_j))
=\kappa\varepsilon^4|k|^2+O(\varepsilon^6).
$$

Setze $h=\varepsilon^2$ und $v_n=(c_n-c_{n-1})/h$
fuer die betrachtete Fouriermode. Die Update-Matrix
in $(c_n,v_n)$ ist
$I+h\begin{pmatrix}0&1\\-\alpha\kappa |k|^2&
-(d_0+2d_s q\kappa)\end{pmatrix}+o(h)$, denn
$v_{n+1}=p v_n-\alpha\ell c_n/h$ und
$c_{n+1}=c_n+h v_{n+1}$.
Auf fixen Zeitintervallen $t=nh$ konvergieren
die Matrixpotenzen fuer jedes feste k. Das lineare
Grenzgesetz ist damit die gedaempfte Wellengleichung

$$
c_{tt}+(d_0+2d_s q\kappa)c_t=\alpha\kappa\Delta c .
$$

Hier kommen die zweite Zeitableitung aus dem
Exponentialfilter und die Ortsableitung aus dem
Nachbarread. Beide Koeffizienten sind aber nur im
explizit abgestimmten Grenzfall sichtbar. Diese
Aussage ist keine endliche FIFO- oder
Nichtlinearitaetskontrolle und kein Beweis, dass
Knoten von selbst die Abstimmung erreichen.
Das physische mittlere Speicheralter $h m_1$
schrumpft in diesem Grenzfall; langsam wird die
Relaxation wegen des beinahe kritischen Einzelreads,
nicht wegen einer langen physischen Aufbewahrung.

**Entscheidung.** Der reine Positionsread eines
Arrays ruhender FIFO-Lagen liefert keine robuste
inertiale Langwellenmode aus stabilen Einzeltraegern.
Das ist kein Ausschluss nichtstationaerer Knoten,
geloester Richtungsdynamik, eines abgeleiteten
Erhaltungsstroms oder gemeinsamer singulaerer
Skalierungen. Ein solcher Zusatz muesste aus der
Mikrodynamik folgen und unabhaengig den mechanischen
Arbeitsport und den Signalrand bestehen. Die
[festen Polkontrollen](../../tests/test_fifo_lattice_soft_mode.py)
benutzen keine Gittertrajektorien.
