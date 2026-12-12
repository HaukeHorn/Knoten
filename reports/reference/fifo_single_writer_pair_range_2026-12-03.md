# Reichweite zweier lokaler Spuren beim Ein-Schreiber-FIFO

Stand: 2026-12-03. Analytisch, keine Modell- oder Parameterwahl.
Die [Ein-Schreiber-Grenze](fifo_single_writer_subsystems_2026-12-01.md)
gibt bereits eine Reisezeitgrenze fuer beschraenkte Schritte. Hier wird
statt der maximalen Schrittweite der gesamte Rauschweg kontrolliert.
Die Schranke bleibt damit in der langsamen Zeitskala aussagekraeftig.

**Ergebnis.** Bei fester Vergessensrate und begrenzter Drift koennen zwei
weit getrennte Gebiete nicht wie zwei separat vorbereitete, langlebige
lokale Traeger koexistieren. Jedes erfolgreiche Zeitfenster braucht einen
schnellen Hin- und Rueckweg desselben Kopfes. Oberhalb der rauschfreien
Reichweite wird die gemeinsame Persistenz bei schwachem Rauschen nicht
langlebig: Ihre mittlere Dauer bleibt hoechstens in der Groessenordnung
der Vergessenszeit.
Das gilt fuer **lokales Gewicht tatsaechlich gespeicherter Punkte**, nicht
fuer beliebige nichtlokale Zustandszerlegungen.

## Das gemeinsame Zeitfenster

Seien $A,B\subset\mathbb R^d$ fest, mit Abstand $D>0$, und
$0<\alpha<1$, $q=1-\alpha$. Im nativen FIFO mit $H$ gespeicherten Positionen
einschliesslich des aktuellen Kopfes ist

$$
M_A(n)=\sum_{j=0}^{H-1}\alpha q^j\mathbf1_A(x_{n-j})
$$

das unnormierte Gewicht in $A$, analog fuer $B$. Das additive
Gaussrauschen sei unabhaengig pro Schritt und isotrop. Fuer die
langsame Zeitskala gelte $\eta=g\alpha$, $\varepsilon=\sigma\sqrt\alpha$.
Die Drift pro Schritt hat dann Betrag hoechstens $\alpha V$ mit
$V=g\sup_x|\nabla K(x)|$, weil die Gewichtssumme hoechstens eins ist.
Alle folgenden Schranken gelten sogar fuer jede adaptierte Drift mit
dieser Normschranke.

Fordere in beiden Gebieten durchgehend Gewicht mindestens
$\beta\in(0,1)$ und sei $\tau$ der erste Schritt, der diese Forderung
verletzt. Waehle $L$ als kleinste positive ganze Zahl, fuer die
der Altersrest $[q^L-q^H]_+<\beta$ ist. Setze $T=\alpha L$.
Bei fehlendem Besuch in den letzten $L$ Schreibschritten kann ein
Gebiet hoechstens diesen Altersrest enthalten; insbesondere gelten
$L\le H$ und $T\le\log(1/\beta)+\alpha$. Die strikte Ungleichung
fuer den Altersrest ist noetig, da Gleichheit mit $\beta$ erlaubt ist.

Unter Ueberleben bis zum Ende eines Blocks mit $3L$ Schritten gibt es
einen A-Besuch im ersten, einen B-Besuch im zweiten und einen A-Besuch
im dritten Teilfenster: An deren Enden muss jeweils das verlangte lokale
Gewicht erreicht sein. Waehle zu diesem B-Besuch den letzten A-Besuch
davor und den ersten A-Besuch danach. Ihr Abstand ist hoechstens $L$
Schritte. Sonst waere $L$ Schritte nach dem ersten A-Besuch noch kein
weiterer erfolgt und sein Altersrest zu klein. Daher muss mindestens
eine der beiden Querungen $D$ in hoechstens $L/2$ Schritten ueberwinden.
Die Drift kann auf dieser Querung hoechstens $VT/2$ beitragen.

## Persistenzschranke

Setze $\Delta=(D-VT/2)_+$. Bei $\sigma=0$ und $\Delta>0$ endet die
Koexistenz spaetestens nach $3T$ in langsamer Zeit. Bei $\sigma>0$
schreibe fuer die Rauschteilsumme ab Blockbeginn
$Z_k=\sigma\sqrt\alpha\sum_{i=1}^k\xi_i$. Die gefundene Querung verlangt
eine Differenz $|Z_b-Z_a|\ge\Delta$ im Block und damit
$\max_{0\le k\le3L}|Z_k|\ge\Delta/2$. Mindestens eine Koordinate
erreicht dann Betrag $\Delta/(2\sqrt d)$. Die exponentielle
Maximalungleichung fuer die Gauss-Teilsumme (Varianz $3\sigma^2 T$
pro Koordinate, beide Vorzeichen) liefert

$$
p=\min\!\left\{1,,2d\exp\!\left(-\frac{\Delta^2}
 {24d\sigma^2T}\right)\right\},\qquad
\mathbb P(\alpha\tau>3kT)\le p^k .
$$

Die Blockschranke gilt bedingt auf jede Anfangshistorie: Der
Querungsbeweis ist pfadweise, und die neuen Rauschinkremente sind
unabhaengig von der Vergangenheit. Iteration und Integration der
Ueberlebenswahrscheinlichkeit ergeben fuer $p<1$ auch
$\mathbb E[\alpha\tau]\le3T/(1-p)$.

## Entscheidung fuer die Paarfrage

- Bei $2D>V\log(1/\beta)$ mit festem Abstand zum Grenzwert bleibt die
  Schranke fuer kleine $\alpha$ und beliebigen Horizont $H$ wirksam.
  Stetiges Ueberleben ueber drei Wiederbesuchsfenster ist bei kleinem
  $\sigma$ exponentiell unwahrscheinlich. Ein laengerer Speicher hebt
  die Grenze bei fixer Vergessensrate nicht auf.
- Bei festem $\sigma>0$ verschwindet fuer $D\to\infty$ die
  Ueberlebenswahrscheinlichkeit beider lokaler Spuren bereits auf
  einem festen Zeitfenster von Laenge $3[\log(1/\beta)+\alpha]$.
  Zwei getrennte Traeger, deren isolierte Ueberlebenswahrscheinlichkeiten
  in diesem Fenster positiv bleiben, haetten im unabhaengigen
  Referenzvergleich eine positive gemeinsame Wahrscheinlichkeit.
  Dieser Paargrenzfall ist fuer denselben lokalen Readout ausgeschlossen.
- Nicht entschieden: nahe oder gemeinsam wandernde Muster, nichtlokale
  Traeger und Modellvarianten mit anderer Vergessensskalierung. Die
  Reichweite ist keine Signalgeschwindigkeit. Eine entfernte
  Gaussantwort im Readout ist kein zweiter Schreibkanal.

Die Primaerarbeit [Alamdari, Fata und Smith](https://doi.org/10.1177/0278364913504011)
bietet die deterministische Analogie der maximalen Wiederbesuchszeit.
Sie liefert nicht die FIFO-Altersgrenze oder die stochastische
Kontrolle in langsamer Zeit. Beides folgt hier aus der nativen Regel.
