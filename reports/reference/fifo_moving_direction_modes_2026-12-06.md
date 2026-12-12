# Frei gewaehlte Laufrichtung und instabile Wellen im Memory-Gitter

Stand: 2026-12-06. Rauschfreier Einzel-FIFO und deklarierter
harmonischer Mehrschreiber-Vergleich, keine Zieltrajektorie.
Anschluss an den [Gittertest ruhender Speicher](fifo_lattice_soft_mode_2026-12-06.md).

**Ergebnis.** Ein einzelner repulsiver FIFO kann oberhalb
der Ruheschwelle stabil geradeaus laufen. Die Richtung ist
nicht vorgegeben. Im mitbewegten Gittervergleich liefert
ihre Symmetrie tatsaechlich eine weiche wellenartige
Antwort, ohne die ruhende Einzellage an den kritischen
Punkt zu setzen. Beim hier geprueften verzoegerten
harmonischen Nachbarread ist diese Antwort aber instabil.

## Ein einzelner FIFO waehlt eine Geschwindigkeit

Schreibe die normierten Altersgewichte $p_j$ mit
$m_1=\sum_j j p_j>0$. Fuer den repulsiven Gausskernel
mit Breite s fasse Amplitude und Kopplung in $G>0$.
Die gerade Bahn $x_n=n v e$ mit $|e|=1$ ist exakt,
wenn

$$
1=G\sum_j j p_j e^{-j^2 v^2/(2s^2)}.
$$

Fuer $Gm_1>1$ gibt es genau ein $v>0$, weil die Summe
strikt faellt. Die Lage wird nicht an die Schwelle
zurueckgesteuert; es entsteht ein neuer Laufzustand.
Dessen Existenz im kontinuierlichen Vergleich war
schon als [Gerade oberhalb der Ruheschwelle](fifo_finite_feedback_collapse_2026-12-01.md#positivkontrolle-oberhalb-der-schwelle-kann-der-kopf-wandern)
bekannt. [Kopp und Klapp](https://doi.org/10.1103/PhysRevE.107.024611)
finden verwandte Eigenbewegung bei festem Zeitverzug.

Die Faktoren der linearen Verschiebungsantwort
folgen aus

$$
(z-1)\left[1-\sum_{j\ge1} b_j
       (z^{-1}+\cdots+z^{-j})\right]=0 .
$$

Quer ist $b_j=G p_j e^{-j^2v^2/(2s^2)}>0$ und
$\sum j b_j=1$. Fuer $|z|\ge1$ verlangt Gleichheit
in der Dreiecksungleichung $z=1$. Die Klammer
hat dort eine einfache Nullstelle mit Ableitung
$\sum j(j+1)b_j/2>0$. Zu der Translation kommt also
die Richtungsvariation, die in Ortskoordinaten
einen mit n wachsenden Versatz erzeugt.
Laengs lautet der Koeffizient
$b_j(1-j^2v^2/s^2)$. Bei festem endlichem H und
hinreichend kleinem v sind alle diese Koeffizienten
nichtnegativ und ihre gewichtete Summe ist
strikt kleiner als eins. Im ungekappten geometrischen
Fall ist bei kleinem v die negative Schwanzsumme
exponentiell klein in $1/v$; sie kann das strikt
quadratische Defizit nicht kompensieren.
Damit bleibt laengs nur die neutrale Translation.

Fuer endliches H liefert das auch lokale
nichtlineare Stabilitaet: Nach Quotientieren der
Translation benutze die Inkremente $x_n-x_{n-1}$
als Zustand. Ihre Fixpunkte bilden die Sphaere der
Laufrichtungen bei festem Betrag v. Alle nicht
tangentialen Faktoren kontrahieren. Nahe
Inkrementhistorien konvergieren daher zu einer
benachbarten Geraden, nicht zu einem kritischen
Stillstand. Das ist keine globale Formation oder
Rauschstabilitaet.

## Ein Test der selbstgewaehlten Richtungsfreiheit

Setze im Gittervergleich mehrere Schreiber auf
mitbewegte Gitterlagen $r_i+nve$. Wie im ruhenden
Vergleich lesen sie die gespeicherten **Positionen**
der Nachbarn. Hier sei der Kreuzread harmonisch:
symmetrische nichtnegative Koeffizienten $B_r$,
in jeder Ortsrichtung gleich. Ihre Summe sei
$b=\sum B_r$ und
$\ell(k)=\sum B_r(1-\cos(k\cdot r))$.
Gitter, mehrere Schreiber und harmonische
Kopplung sind Inputs. Ein allgemeiner
entfernungsabhaengiger nativer Gauss-Kreuzread
wird nicht durch diese Annahme beschrieben.

Die Kreuzkraft der Grundbahn ist der lineare
Schleppterm $-b m_1 v e$. Deshalb gilt fuer
$d_j=p_j[G e^{-\nu j^2}-b]$,
$\nu=v^2/(2s^2)$, die Geschwindigkeitsbilanz
$\sum_j j d_j=1$. Der querliegende charakteristische
Block der Fouriermode lautet

$$
F(z,k)=z-1-\sum_j d_j(1-z^{-j})
      +\ell(k)\sum_j p_j z^{-j}.
$$

Anders als beim ruhenden Gitter ist der
Translationsfaktor fuer $k=0$ durch die
Richtungsfreiheit doppelt, ohne weitere
kritische Parametereinstellung. Setze $z=e^\lambda$
und definiere $D_j=\sum_l l^j d_l$,
$A=(1+D_2)/2$ und $C=(1-D_3)/6$. Dann ist bei
kleiner Steifigkeit $\ell$

$$
F(e^\lambda,k)=\ell+A\lambda^2+C\lambda^3
                    -m_1\ell\lambda+O(\lambda^4+\ell\lambda^2).
$$

Falls $A>0$, ergeben sich die wellenartigen
Zweige

$$
\lambda_\pm
=\pm i\sqrt{\ell/A}
+\frac{3m_1(1+D_2)+1-D_3}{12 A^2}\ell
+O(\ell^{3/2}).
$$

Die Richtungsfreiheit liefert also die lineare
Frequenz in $|k|$, aber nicht automatisch das
richtige Daempfungsvorzeichen. Der Mechanismus
ist verwandt mit der Rolle freier Laufrichtungen
bei [Toner und Tu](https://doi.org/10.1103/PhysRevE.58.4828);
deren hydrodynamischer Erhaltungsstrom ist hier
nicht vorausgesetzt.

## Vorzeichen bei geometrischen Altersgewichten

Im ungekappten Fall sei $p_j=(1-q)q^j$,
$0<q<1$. Das Wahrscheinlichkeitsmass $\mathbb P_0$
auf positiven Altern hat Gewichte $j p_j/m_1$.
$\mathbb P_\nu$ ist dieses Mass, umgewichtet mit
$e^{-\nu j^2}$. Aus der Geschwindigkeitsbilanz
folgt fuer $P(j)=j^2-3m_1 j$

$$
3m_1(1+D_2)+1-D_3
=(1+b m_1)\big[\mathbb E_0 P-\mathbb E_\nu P\big].
$$

Denn $\mathbb E_0 P=1+3m_1$ fuer geometrische
Gewichte und
$P(j)-\mathbb E_0 P=(j+1)(j-1-3m_1)$
hat nur einen Vorzeichenwechsel. Bei $\nu>0$
gewichtet der strikt fallende Faktor
$e^{-\nu j^2}$ den negativen Bereich staerker.
Durch Subtraktion seines Wertes am
Vorzeichenwechsel und Mittelung wird
$\mathbb E_\nu P<\mathbb E_0 P$ strikt.
Also ist der Realteil der weichen Wellenfaktoren
bei $A>0$ **positiv**.

Bei $A<0$ ist bereits $F(e^\lambda,0)<0$ fuer
kleines reelles $\lambda>0$, waehrend es fuer
grosse $\lambda$ positiv wird. Bei $A=0$
ist $C>0$ wegen desselben Vorzeichens; zwei
der drei kleinen Wurzeln von
$\ell+C\lambda^3+o(\ell+|\lambda|^3)=0$
haben positiven Realteil. Der ungekappte
geometrische Vergleich ist damit bei jeder
positiven Laufgeschwindigkeit fuer hinreichend
kleine positive raeumliche Steifigkeit instabil. Ein
endlicher Kontrollfall ist $H=2$: $d_1=1$
erzwingt $A=1,C=0$, also ebenfalls Wachstum
fuer $\ell>0$. Das ist kein Ausschluss aller
anderen endlichen Horizonte oder anderer
Kreuzgeometrien.

**Entscheidung.** Eine langsame Richtungsvariable
kann ohne Einstellung auf kritischen Stillstand
entstehen. Der direkte verzogerte Positionsread
macht aus ihr im geprueften Gitter aber keine
robuste kausale Welle. Ein stabilisierender
Kandidat muss nun denselben Richtungszweig
erhalten und seinen Realteil aendern, statt
nur die Wellenfrequenz zu treffen. Die
[festen Polkontrollen](../../tests/test_fifo_moving_direction_modes.py)
pruefen die Gerade und beide Vorzeichen
der Stabilitaet, keine Gittertrajektorie.
