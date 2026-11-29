# Stabilitaet und Phasengegenprobe des internen FIFO-Kernels

**Fortsetzung:** [Paarvergleich mit getrennter Arbeitsbilanz](fifo_pentagon_pair_2026-11-29.md).

Stand: 2026-11-29. Feste Kopplung $k=1/8$, Breite und
Bahnradius $\sigma=r=1/25$, Rotortraegheit $M_sL^2=16$.
Fortsetzung des [internen Kernels](fifo_internal_kernel_pentagon_2026-11-29.md).
Keine Parametersuche, keine native Zieltrajektorie.

**Ergebnis.** Die treue Nennbahn ist nach Reduktion der
Symmetrien linear und fuer eine endliche, mit der
Stoerungsgroesse wachsende Zeit nichtlinear stabil.
In dieser Zeit bleiben Kopier- und historische Fehler
klein, aber nicht exakt null. Ein erhaltungsgleicher
Impuls liefert ein Gegenbeispiel zum zwingenden
Vorzeichenwechsel der um das freie Mittel zentrierten
Amplitude an aufeinanderfolgenden Writes.

## 1. Flug mit explizitem Intervallrest

Nur der zuvor unangesprochene Speichermodus aendert
seinen linearen Flug. Schreibe $d_*(t)=d_+\cos t+
v_+\sin t$, mit dem exakten Abstand und der relativen
Geschwindigkeit direkt nach dem Write. In $(\delta Q,
\delta P/\Omega_g)$ gilt im lokalen Schrittparameter
$z=(t-t_j)/h$, $h=T/16$,

$$
\frac{dY}{dz}=\Omega_g h
\begin{pmatrix}0&1\\-(1+kG_\sigma(d_*(t_j+hz)))&0\end{pmatrix}Y,\qquad
Y(0)=I .
$$

Fuer komplexes $z$ setzt man $|d|^2$ analytisch als
$d\cdot d$ ohne Konjugation fort. Auf $|z|\le4$ ist
$|\operatorname{Im}(t_j+hz)|\le4h$.
Aus der harmonischen Fortsetzung folgt

$$
\operatorname{Re}(d_*\cdot d_*)\ge
-(|d_+|^2+|v_+|^2)\sinh^2(4h).
$$

Sei $B$ die daraus folgende obere Schranke fuer
$|G_\sigma|$. Entlang gerader komplexer Segmente
liefert die Matrixnorm
$\|Y\|_\infty\le M=\exp[4\Omega_g h(1+|k|B)]$.
Die Cauchy-Schranke begrenzt jeden weggelassenen
Eintragsrest bei $z=1$ durch
$M4^{-61}/(1-1/4)$. Die symmetrische Fehlerschranke
wird zu jedem Taylorpolynom vom Grad 60 addiert.
Der [Intervalltest](../../tests/test_fifo_restored_pentagon.py)
bildet dann das geordnete Produkt der 16 Einschliessungen.
Zur unabhaengigen Kontrolle wird die Ebenenkarte mit
Differenzen der nichtlinearen Energieschnitt-Karte
verglichen; diese Differenzen sind nicht der Beweis.

## 2. Spektrum und endliche Stoerungszeit

Wie beim [ungekoppelten Fuenfeck](fifo_restored_pentagon_2026-11-29.md)
folgen kanonischer Write, Flug, Rotor-Rueckwirkung
und Mitdrehung auf der festen Gesamtenergie. Der
Kopplungsterm samt Gradient verschwindet auf der
Nennbahn, daher bleibt der Rang-eins-Term des Rotors
unveraendert. Der Drehimpuls ist dort nicht null.
Nach Fixierung des Gesamtimpulses und des vollen
Drehimpulsvektors und Quotient nach Schwerpunkt
und Restrotation bleiben drei Quermodenpaare und
sieben Ebenenpaare.

Im reziproken Parameter $u=\xi+\xi^{-1}$ nach
[Broucke](https://ntrs.nasa.gov/api/citations/19700005781/downloads/19700005781.pdf)
werden die Symmetriefaktoren $u-2$ und $u-\beta$
quer und $(u-\beta)^2(u-2)$ in der Ebene abgeteilt.
Die nachfolgenden strikten Vorzeichenwechsel
erfassen je eine Wurzel; alle liegen in $(-2,2)$:

- Quer: $(-.39,-.37)$, $(.36,.39)$, $(1.07,1.09)$.
- Ebene: $(-1.990,-1.980)$, $(-1.760,-1.745)$,
  $(-1.625,-1.610)$, $(-1.280,-1.260)$,
  $(1.735,1.755)$, $(1.935,1.955)$, $(1.975,1.995)$.

Rationale Bisektion und Intervallwinkel isolieren
alle zehn Winkel $\omega_j=\arccos(u_j/2)$.
Fuer alle 18 182 ganzzahligen Kombinationen
$0<\sum_j |m_j|\le5$, bis auf Gesamtvorzeichen,
wird $\operatorname{dist}(m\cdot\omega,2\pi\mathbb Z)>
2\cdot10^{-6}$ nachgewiesen. Beide moeglichen
Orientierungen der einzelnen Eigenwinkel sind
durch die Vorzeichen der $m_j$ enthalten.

Die auf der Nennbahn transversale und analytische
Return-Karte hat damit auf dem festen
Energie-Impuls-Drehimpuls-Blatt eine Birkhoff-Normalform
bis zu Hamilton-Grad fuenf. Vgl.
[Sansottera, Giorgilli und Carletti](https://arxiv.org/abs/1510.06561).
In geeigneten Koordinaten ist
$F(z)=S\Phi^1_{H_4(I)}(z)+O(\|z\|^5)$, wobei
die quartische Hamilton-Funktion nur von den
Wirkungen abhaengt und beide Hauptfaktoren den Radius
erhalten. Also $r_{n+1}\le r_n+C r_n^5$.
Fuer hinreichend kleine Anfangsgroesse $\epsilon$
bleibt $r_n\le 2\epsilon$ fuer mindestens
$\lfloor(32C\epsilon^4)^{-1}\rfloor$ Writes.
Die Konstanten sind nicht kalibriert; das ist
keine unendliche Stabilitaet und kein numerisches
Lebensdauerversprechen.

Der Kopierfehler ist eine glatte Beobachtung, die
auf der Grundbahn null ist. Fuer jeden der drei
gespeicherten Altersplaetze vergleicht man im
Schwerpunktframe mit dem wirklichen Kopf am
entsprechenden aelteren Schnitt. Die gemeinsame
Drehung kann langfristig driften, aber ihre
Einzelschritt-Abweichung ist $O(\epsilon)$ und fuer
den Vergleich sind hoechstens drei Schritte
zu rekonstruieren. Daher sind beide Fehler
durchgehend $O(\epsilon)$ in diesem Zeitfenster
(fuer die historische Diagnose nach den ersten
drei Writes). Der Galilei-Boost wird wie zuvor
ueber die Schwerpunkte der Ablesezeitpunkte entfernt.

## 3. Gegenprobe: Der Write kann die freie Phasenregel brechen

Lasse am ersten eingehenden Schnitt alle Orte gleich
und fuege quer zur Ebene den Impuls
$\epsilon(1,-1-\beta,1+\beta,1,-2)$ hinzu.
Er ist die Differenz zweier impuls- und
drehimpulsfreier Richtungen: Die vier unterschiedlichen
Punkte folgen der Relation
$(1-s)(s^2-\beta s+1)=0$ fuer die Schrittphase $s$;
der zweite Anteil liegt auf dem positionsgleichen
Traeger und aeltesten Register. Die quer zur Ebene
addierte kinetische Energie wird einmal beim Start
dem Rotor entnommen. Es wird nichts nachgeladen.

Nach dem ersten Write bleiben alle Orte exakt
unveraendert gegenueber der dortigen Grundbahn,
also $Q=0$, aber $P\ne0$. Ein freier isolierter
Modus wuerde im Nennflug gerade sein Maximum
$Q_{\rm max}^2=|P|^2/\Omega_g^2$ erreichen.
Aus der zertifizierten Querkarte inklusive des
darauffolgenden Writes ergibt sich stattdessen

$$
\lim_{\epsilon\to0}\frac{|Q_{\rm nach\;Write\;2}|^2}
 {Q_{\rm max}^2}\in(0.0062,0.0064).
$$

Bezogen auf den Mittelwert dieser freien Schwingung
liegen **beide** Amplituden darunter. Das ist ein
Gegenbeispiel zum Vererben des freien Vorzeichenwechsels
auf den ganzen FIFO-Schritt, keine Aussage ueber eine
statistische Langzeitkorrelation. An der naechsten
eingehenden Grenze sind zudem Kopier- und
Vergangenheitsfehler nicht exakt null: Ihre
transversalen Ableitungen in dieser Richtung
liegen in $(-1.73,-1.71)$ bzw. $(-.24,-.22)$.
Ein endlicher Gegencheck mit $\epsilon=10^{-5}$
prueft dieselben Intervalle fuer die skalierten
Groessen im echten Write-Flug-Write.

Eine unveraenderte freie Phasenregel ist damit kein
Ausgangspunkt fuer Zufall. Ein naechster Paarvergleich
muss die tatsaechliche Write-Folge und den Austausch
mit den Uhren messen. Die isolierte Naheschaetzung
gilt nicht direkt fuer ein Paar, dessen einzelne
Energie- und Drehimpulsblaetter sich aendern.
