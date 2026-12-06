# Der begrenzte FIFO-Kanal traegt nicht das ideale Singulett

Stand: 2026-12-06. Fortsetzung der
[CHSH-Schranke fuer den FIFO-Kanal](fifo_bell_transport_budget_2026-12-06.md).
Kein neuer Messmechanismus, keine eingesetzte Quantenregel und keine
Bahnsimulation. Die Singulett-Statistik ist ausschliesslich Referenz.

**Ergebnis.** Ein festes, endliches FIFO-Messprotokoll mit
beschraenkter Drift und positivem Gaussrauschen kann nicht die
ideale Singulett-Statistik fuer alle Messrichtungen reproduzieren.
Dies gilt innerhalb des deklarierten Vertrags auch mit klassischen
Fernsignalen durch Besuche und verrauschte Gaussfeldmessungen.
Anders als eine einzelne CHSH-Zahl prueft die folgende Familie
auch die ausbleibenden Fehler bei benachbarten Messrichtungen.

## Eine Kette statt vier Einstellungen

Beide Stationen haben je $m\ge2$ Einstellungen, die unabhaengig
von der Praeparation und frisch gewaehlt werden. Ergebnisse
sind immer binaer; auch leere Protokolle geben einen Wert.
Definiere den Fehlerwert

$$
I_m=\Pr(A_0=B_{m-1})
 +\sum_{j=0}^{m-1}\Pr(A_j\ne B_j)
 +\sum_{j=0}^{m-2}\Pr(A_{j+1}\ne B_j),
$$

wobei jede Wahrscheinlichkeit auf das zugehoerige
Einstellungspaar bezogen ist. Ein lokaler Antworttisch
kann nicht zugleich alle Nachbarn gleich machen und
die Enden verschieden: $I_m\ge1$. Ein nichtlokaler
Anteil kann $I_m$ bis null senken, aber nie darunter.
Bei unabhaengig uniformen Einstellungen kann man alle
Versuche werten: Ein Fehler auf einer der Kanten bekommt
Gewicht $m^2$, alle anderen Versuchsausgaenge Gewicht null.
Es ist keine Auswahl nach Ankunft oder Ausgang erforderlich.

Fuer das Singulett drehe das Vorzeichen von B um und
verteile die Messachsen abwechselnd in Winkelschritten
$\pi/(2m)$ auf einem Halbkreis. Jeder Fehlerterm hat
Wahrscheinlichkeit $\sin^2(\pi/(4m))$, einschliesslich
der entgegengesetzt gewerteten Schlusskante. Also

$$
I_m^{\rm sing}=2m\sin^2(\pi/(4m))\le\frac{\pi^2}{8m}.
$$

Die Kette geht auf [Braunstein und Caves](https://www.sciencedirect.com/science/article/pii/0920563289904416)
zurueck. [Barrett, Kent und Pironio](https://arxiv.org/abs/quant-ph/0605182)
zeigen damit, dass maximal verschraenkte Korrelationen
keinen positiven lokalen Anteil haben. Der neue Test hier
bestimmt einen solchen Anteil bzw. eine Fehlergrenze fuer
den konkreten verrauschten FIFO-Kanal.

## Warum ein endlicher verrauschter Kanal lokal bleibt, wenn das Signal ausfaellt

Seien die Driftmittelwerte des Kopfschritts relativ zum
aktuellen Ort gleichmaessig durch $V\alpha$ beschraenkt,
bei isotroper Gaussvarianz $\alpha\sigma^2>0$. Alle
bedingten Uebergaenge enthalten dann denselben positiven
Dichteteil fuer den Schrittvektor $z$: das Minimum der
Gaussdichte ueber Mittelwerte $|v|\le V\alpha$.
Es ist proportional zu
$\exp[-(|z|+V\alpha)^2/(2\alpha\sigma^2)]$ und besitzt
eine feste Masse $\beta_x>0$.

Schreibe jeden bedingten Uebergang als diesen gemeinsamen
Teil plus ein nichtnegatives Restgesetz. In einer
Kopplung aller Einstellungen kann man mit derselben
Bernoulli-Ziehung und demselben Schritt aus dem
gemeinsamen Teil ziehen. Auf dem Ereignis, dass dies in
allen $N$ Schritten geschieht, ist der ganze rohe FIFO-Pfad
in allen Armen gleich. Gleiches gilt fuer hoechstens $M$
passive Gaussmesswerte mit positiver Messvarianz und
gleichmaessig beschraenktem Mittelwert: Jeder hat einen
gemeinsamen Dichteanteil der Masse mindestens $\beta_y>0$.
Ohne solche Messwerte entfaellt dieser Faktor.

Damit gibt es im **ungekappten** Messprotokoll einen
einstellungsunabhaengigen lokalen Anteil von mindestens
$\beta_x^N\beta_y^M>0$. Auf diesem Ereignis hat jeder
Detektor dieselben Daten ueber alle Einstellungen hinweg
und benutzt nur seine eigene Einstellung zur Auswertung.
Die Kopplung aendert keines der Einzelergebnisse im Gesetz.
Folglich kann die Kette nicht beliebig kleine Fehlerwerte
erreichen, anders als beim idealen Singulett. Diese
Schranke kann numerisch sehr klein sein. Sie behauptet
keinen gleichmaessigen positiven Anteil im Limes
$N\to\infty$, verschwindenden Rauschens oder unbegrenzter
Messpraezision. Ein perfekter klassischer Bitkanal ohne
gemeinsamen Dichteanteil ist nicht von ihr erfasst.

## Staerkerer endlicher Test bei bekanntem Abstand

Nutze nun die Pufferkappung des vorherigen Tests. $P$
bezeichne je Einstellung das volle, $Q$ das gekappte
Pfad- und Messgesetz. Aus der gemeinsamen
Rauscheinkopplung des lokalen Vergleichs folgt
$I_m(Q)\ge\ell$ mit $\ell=1-p(D-2r)>0$, unabhaengig
von der Zahl der Einstellungen. Sei die uniforme
Gauss-Verschiebungsbilanz

$$
\mathcal B=\tfrac12(TU_r^2/\sigma^2+MA_r^2/\nu^2)
$$

wie im vorherigen Test, mit Driftfehler $U_r$, Feldfehler
pro Wert $A_r$, Zeitfenster $T$ und Messfehler $\nu$.
Statt einer additiven Schranke fuer jedes seltene Ereignis
verwenden wir das Moment des Dichteverhaeltnisses:

$$
\mathbb E_P[(dQ/dP)^k]\le e^{k(k-1)\mathcal B}
\qquad (k>1).
$$

Bedingt auf denselben Pfad-Praefix ist der jeweilige
Faktor das Verhaeltnis zweier Gaussdichten mit gleicher
Varianz. Sein $k$-tes Moment ist das Exponential von
$k(k-1)$ mal der halben quadrierten normierten
Mittelwertdifferenz. Iterierte bedingte Erwartungen
addieren die uniformen Schranken, auch fuer adaptierte
Driften. Vgl. [Mironov](https://arxiv.org/abs/1702.07476)
fuer diese Gauss-Kompositionsrechnung.

Fuer einen Kettenfehler $F$ folgt mit Hoelder
$Q(F)\le e^{(k-1)\mathcal B}P(F)^{1-1/k}$.
Summation ueber die $2m$ Kanten und Konkavitaet liefern

$$
I_m(P)\ge e^{-k\mathcal B}\,
    \frac{\ell^{k/(k-1)}}{(2m)^{1/(k-1)}}.
$$

Fuer jedes feste $k>2$ faellt die Untergrenze langsamer
als $1/m$. Beispielsweise genuegt bei $k=3$ jede ganze
Einstellungszahl
$m>\pi^4 e^{6\mathcal B}/(32\ell^3)$, sofern $m\ge2$,
fuer einen Widerspruch zur idealen Referenz. Das ist
ein endliches, bedingtes Falsifikationskriterium, keine
praktische Garantie ueber erreichbare Stichprobengroesse
oder den Vergleich mit einem beliebig verrauschten
Singulett-Experiment.

Die [festen Kontrollen](../../tests/test_foundation_feasibility.py)
pruefen Kettenparitaet, Singulett-Referenz und Gaussmoment.
Die Schlussfolgerung gilt fuer den spezifizierten
klassischen Informationsfluss. Eine vereinheitlichte
Architektur muesste eine Messstatistik jenseits dieses
Kanals herleiten, nicht bloss den Rauschfehler reduzieren
oder einen einzelnen CHSH-Wert treffen.
