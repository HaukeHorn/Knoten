# Ein Bell-Test mit begrenztem FIFO-Transport

Stand: 2026-12-06. Bedingter Zwei-Stationen-Test, keine neue native
Messregel und keine Simulation. Verbindet die
[lokale Signalgrenze](fifo_local_signal_2026-12-01.md) mit dem
[Bell-Vertrag](../../docs/reference/foundation_feasibility.md).

**Ergebnis.** Ein einzelner klassischer Schreiber kann eine
CHSH-Ueberschreitung durch Kommunikation ermoeglichen. Ist die
Querung im Messfenster selten und sind zusaetzliche Gauss-Readouts
nur mit endlicher Genauigkeit verfuegbar, ist die maximal
moegliche Ueberschreitung explizit beschraenkt. Bei grossem
Abstand und festem Zeit- und Messbudget geht die Schranke gegen 2.

## Das Protokoll und der reine Besuchskanal

Seien A und B zwei feste Messregionen im Abstand $D>0$.
Die Einstellungen $a,b\in\{0,1\}$ werden nach der Praeparation
frisch, unabhaengig und gleichverteilt gezogen. Beide Stationen
geben immer ein Ergebnis aus $\{-1,1\}$ ab, auch wenn der
Schreiber nicht kommt. Zunaechst darf die Einstellung nur
bei einem Besuch der eigenen Station auf den Kopf wirken.
Als Daten sieht jeder Detektor nur seine Einstellung und
das lokale FIFO-Protokoll. Lokale Zufallszahlen und eine
gemeinsame Vergangenheit sind erlaubt, aber unabhaengig
von der aktuellen Einstellungswahl.

Kopple die vier alternativen Einstellungsarme mit derselben
Anfangshistorie und denselben Zufallszahlen. Die erste
betretene Region ist vor jedem einstellungsabhaengigen
Update in allen Armen dieselbe. Wenn in keinem Arm beide
Regionen erreicht werden, hat die andere Region in allen
Armen dieselbe passive Historie. Die besuchte Region
kann dann nur auf ihre eigene Einstellung reagieren.
Die so gekoppelte Vierertabelle ist auf diesem Ereignis
Bell-lokal. Sie braucht keine gemeinsame Messbarkeit der
vier Ausgaben in einem realen Versuch.

Sei $p_*$ die Wahrscheinlichkeit, dass **mindestens einer**
der vier gekoppelten Arme beide Regionen erreicht. Die
gute Tabelle hat $|S|\le2$, die schlechte $|S|\le4$.
Ohne Aussortieren irgendwelcher Versuche folgt

$$
|S|\le 2+2p_* .
$$

Sei $p_{\rm act}$ dagegen der Anteil der Durchlaeufe mit
beiden Besuchen bei tatsaechlich zufaelliger Messwahl.
Die erste Region ist dieselbe und die Ankunft in der zweiten
haengt bis zum Eintritt hoechstens von **einer** Einstellung
ab, naemlich der in der ersten Region. Damit gilt
$p_*\le2p_{\rm act}$, also auch $|S|\le2+4p_{\rm act}$.
Fuer $|S|=2\sqrt2$ sind mindestens $\sqrt2-1$ im ersten
und $(\sqrt2-1)/2$ im zweiten Sinn noetig. Die beiden
Wahrscheinlichkeiten sind nicht identisch.

## Wie Abstand und Messzeit die Querung begrenzen

Setze $T=N\alpha$, Driftschranke pro Update $V\alpha$ und
Innovationen $\sigma\sqrt\alpha\,\xi_i$ in $d$ Dimensionen.
Eine Querung in irgendeinem Arm verlangt zwei Zeitpunkte,
deren Differenz der gemeinsamen Rauschteilsumme mindestens
$D-VT$ im Betrag ist. Damit muss eine Koordinate im
Messfenster mindestens $(D-VT)/(2\sqrt d)$ erreichen.
Die [Gauss-Maximalabschaetzung](https://arxiv.org/abs/1808.03204)
liefert bei $D>VT$ und $\sigma>0$

$$
p_*\le p(D)=\min\!\left\{1,2d
        \exp\!\left[-\frac{(D-VT)^2}{8d\sigma^2T}\right]\right\}.
$$

Es ist dieselbe Rauschfolge in allen Armen, daher kein
zusaetzlicher Faktor vier. Bei $\sigma=0$ und $D>VT$ ist
die Querung unmoeglich; bei $D\le VT$ verwenden wir die
triviale Schranke eins. Keine Aussage ueber einen harten
Signalkegel bei Gaussrauschen folgt daraus.

## Direkter Fernzugriff bei endlicher Genauigkeit

Als **deklarierte Erweiterung des Messvertrags** seien
passive Gaussfeldmessungen und optional additive,
einstellungsabhaengige Testkraefte aus den beiden Regionen
zugelassen. Die Messdaten regeln den Kopf nicht nach.
Zum Vergleich kappe jeden Testkraftkanal ausserhalb seines
Puffers vom Radius $r$ und jede Feldmessung auf die im
eigenen Puffer liegenden Quellen. Die native Selbstkraft
und FIFO-Ablage bleiben im Vergleich unveraendert. Bedingt
auf denselben bisherigen Pfad sei die Differenz der beiden
Driften pro langsamer Zeiteinheit hoechstens $U_r$.
Bei festen Gaussbreiten und beschraenkter Quellmasse ist
$U_r\le C_1e^{-r^2/(4s^2)}$ fuer eine groesste Breite $s$.
Bei rein besuchsgebundenen Einstellungen ist $U_r=0$.
Die Feldmittelwerte aendern sich pro Messwert hoechstens
um $A_r\le C_0e^{-r^2/(2s^2)}$, wie beim
[geglaetteten FIFO-Protokoll](fifo_field_local_closure_2026-12-01.md#was-bei-endlicher-messgenauigkeit-in-b-ankommt).

Es gebe zusammen hoechstens $M$ vorab festgelegte
skalare Messwerte, mit unabhaengigem Gaussmessfehler der
Standardabweichung $\nu>0$. Bedingt auf denselben Pfad
haben die Beobachtungsgesetze nur verschiedene Mittelwerte.
Die Kettenregel der relativen Entropie fuer Pfad und
anschliessendes Messprotokoll gibt bei $\sigma>0$

$$
D_{\rm KL}\le\tfrac12(TU_r^2/\sigma^2+MA_r^2/\nu^2).
$$

Das folgt aus der KL-Distanz zweier Gaussgesetze mit
gleicher Varianz: pro Schritt ist der Mittelwertfehler
hoechstens $\alpha U_r$, bei Varianz $\alpha\sigma^2$.
Pinsker und die vier Korrelationen mit Werten in $[-1,1]$
geben fuer das ungekappte Protokoll

$$
|S|\le\min\!\left\{4,\;2+2p(D-2r)+
               4\sqrt{TU_r^2/\sigma^2+MA_r^2/\nu^2}\right\}.
$$

Das gekappte Protokoll hat zwei Puffergebiete mit Abstand
mindestens $D-2r$; fuer $V$ gilt auch dort dieselbe
Driftschranke. Mit $r=(D-VT)/4$ fuer $D>VT$ verschwinden
alle Korrekturterme bei wachsendem Abstand und festem Budget.
Die Ausgangsfunktionen brauchen nicht
Lipschitz-stetig zu sein, da die Totalvariation das ganze
rauschende Protokoll kontrolliert. Nicht erfasst sind
ideale Fernmessung mit unbegrenzter Aufloesung, frei
manipulierbare globale Anfangsdaten oder andere nichtlokale
Kanaele. Insbesondere geht der Kraftvergleich nicht
gleichmaessig auf $\sigma=0$ ueber.

## Entscheidung und Gegenkontrolle

Ein klassischer Ein-Bit-Nullvergleich macht die
Transportgrenze scharf: Mit einer gemeinsamen fairen
Muenzvariable $c$ sind die Ausgaben $c$ und $c\oplus ab$,
wenn ein klassischer Kanal das Bit $a$ liefert. Auf
einem unabhaengig bestimmten Anteil $p$ darf der Kanal
bereitstehen; ohne ihn geben beide $c$ aus. Sende nur
bei $a=1$, sonst gilt in B der Default $a=0$. Das liefert
$S=2+2p$ bei beobachtetem Transportanteil $p/2$ und weiterhin
gleichverteilten Randwerten. Es ist eine kombinatorische
Kontrolle, kein Nachweis fuer die native Bahn oder den
vollen quantenmechanischen Messvertrag. Fuer die
Reproduktion von Singulettkorrelationen durch explizite
Kommunikation siehe [Toner und Bacon](https://doi.org/10.1103/PhysRevLett.91.187904).

Die Schranke gilt bedingt auf jede alte Versuchshistorie.
Sei $S_{\max}$ eine uniforme Obergrenze und $\widehat S$
der Score $8\,$mal Gewinnanteil minus vier. Aus der
bedingten Gewinnschranke $(4+S_{\max})/8$ folgt per
Hoeffding-Abschaetzung fuer $n$ aufeinanderfolgende
Versuche $\Pr(\widehat S\ge S_{\max}+u)\le e^{-n u^2/32}$
fuer $u>0$, ohne IID-Annahme. Zum sequenziellen
Bell-Kontext siehe [Gill](https://arxiv.org/abs/quant-ph/0301059).

**Geltungsgrenze:** Dieser konkrete klassische Messvertrag
kann den Singulett-Score nicht tragen, wenn das kombinierte
Leckbudget zu klein ist. Das ist kein Ausschluss anderer
Messvertraege und kein Beweis, dass eine Ueberschreitung
Quantenstruktur waere. Eine alternative Architektur muss
ihren zusaetzlichen Informationszugriff offenlegen und
nicht nur den CHSH-Wert, sondern auch die physikalischen
Messstatistiken und die beobachtete Signallokalitaet herleiten.
