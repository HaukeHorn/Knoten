# Vom leeren FIFO zur metastabilen relativen Ringform

Stand: 2026-12-03. Verbindet die
[Erstbildung](fifo_empty_ring_formation_2026-12-03.md),
die [relative Verzweigung](fifo_relative_peak_bifurcation_2026-12-03.md)
und die [Lebensdauerschranken](fifo_relative_peak_persistence_2026-12-03.md).
Analytische Aussage, keine Zielbahn und kein Parameterscan.

## Ein geschlossener Bildungsweg im Ringvergleich

Fixiere die staerker verrauschte Ringwahl $p_1=1/2$ aus
der relativen Verzweigung. Waehle dort erst ein hinreichend
kleines festes $\delta>0$ und dann einen festen Punkt knapp
hinter der sekundaeren Positionsverzweigung, noch mit
$\mu<0$. Es werden keine Parameter mit $\alpha$ nachgeregelt.
Die Gleichverteilung hat dann nur die zweite Mode instabil.
Der gegenueberliegende Zwei-Maxima-Ast hat spaeter nur eine
instabile **relative Positionsmode**; der verschobene Ast
ist normalattraktiv. Die freie gemeinsame Rotation wird
in allen Formvergleichen entfernt.

Beginne mit leerem FIFO und festem Kopf, und waehle
$\alpha H/\log(1/\alpha)\to\infty$. Dann tritt die Spur
mit Wahrscheinlichkeit gegen eins in die innere Umgebung
der langlebigen verschobenen Form ein, und ihre Eintrittszeit
ist $O_P(\log(1/\alpha))$ in langsamer Zeit $t=n\alpha$.
**Nach diesem Eintritt** gilt mit Wahrscheinlichkeit gegen
eins die bereits bewiesene untere Lebensdauer $e^{c/\alpha}$
fuer ein festes $c>0$. Das ist die Bildung eines langlebigen
relativen Musters ohne vorgegebene Anfangsspur. Es ist kein
Beweis einer exakten Zweitpassage-Verteilung und kein
Resultat fuer mitlaufende Bifurkationsparameter.

## Deterministische Verbindungen, nicht nur Eigenwerte

Bis zum ersten Altersverlust gilt die exakte
[Zentrierung am uniformen Massenanteil](fifo_empty_ring_formation_2026-12-03.md).
Wir arbeiten damit zuerst untrunkiert. In $H^{-2}$ ist die
gemittelte masselose Gleichung $\dot u=G(u)=\pi_u-m-u$ glatt.
Die Linearisierungen sind $-I$ plus glaettender kompakter
Operator, sodass ihre nichttrivialen Spektralraeume und
Stabilitaetsluecken aus der Rechnung an glatten Dichten
uebertragen werden.

1. **Von uniform zur gegenueberliegenden Form.** Die unstabile
   Mannigfaltigkeit des uniformen Zustands liegt in der
   $\pi$-periodischen Klasse, da der ganze instabile Modenraum
   dort liegt und die Klasse invariant ist. Innerhalb dieser
   Klasse hat die lokale Moden-2-Reduktion die radiale Gleichung
   $\dot a=a(\delta-\gamma a^2+\cdots)$ mit $\gamma>0$:
   Aus der gleichen Koordinate und dem stationaeren Ast folgt
   der kubische Vorzeichenbefund. Im festen Spiegelraum ist
   die Reduktion eindimensional. Fuer kleines festes
   $\delta>0$ fuehrt der zunehmende positive Ast von null
   zum stabilen Radius; die Rotationen geben alle
   Orientierungen des gegenueberliegenden Sattelkreises.
2. **Vom Sattelkreis zur verschobenen Form.** In der
   Spiegelklasse $x\mapsto\pi-x$ (bzw. ihrer Rotation)
   ist der sekundaere superkritische Uebergang ebenfalls
   eindimensional. Der verkleinerte Eigenwert kreuzt nach
   oben und der kubische Koeffizient ist negativ.
   Auf beiden Seiten laufen die lokalen unstabilen Aeste
   des symmetrischen Sattels in die neuen stabilen Fixpunkte.
   Die beiden Endformen sind durch eine gemeinsame Rotation
   verwandt. Fuer festes positives Detuning folgt die
   Verbindung im lokalen Zentrumsmannigfaltigkeits-Chart:
   Zwischen dem repulsiven Ursprung und dem jeweiligen
   ersten stabilen Fixpunkt hat der Skalarfluss kein
   weiteres Nullsignal.

Die zwei Verbindungen folgen somit aus den lokalen
superkritischen Verzweigungen und der Spiegelinvarianz,
nicht aus einem angenommenen globalen Einzugsgebiet.

## Das erste Schreiben trifft die erste Verbindung

Der vorangehende Beweis trifft eine kleine feste
Moden-2-Schwelle in logarithmischer Zeit. Dort muss
die Spur nicht bloss *aehnlich aussehen*, sondern
nahe genug an der ersten deterministischen Verbindung liegen.
Hierzu schreibe die lokale unstabile Mannigfaltigkeit
bei uniform als Graph $S u=h(Eu)$; $E$ ist der zweite
Modenraum und $S$ sein stabiler Rest. Der Graphrest
$S u-h(Eu)$ hat wegen der Invarianz einen homogenen
kontrahierenden Drift, solange die Form klein bleibt.
Genauer ist seine Linearisierung der stabile Fourierblock
plus ein beliebig kleiner Operatorfehler. Die
stabile Luecke ist fest.

Die [bedingte Blockkonzentration](fifo_relative_peak_persistence_2026-12-03.md#ein-bedingter-fehler-pro-block-keine-unabhaengigen-bloecke)
gilt auch fuer die zentrierte, untrunkierte Spur und
beliebige Startkoepfe. Auf einem Block fester Laenge
kontrahiert der deterministische Graphrest. Jede
feste Fehlertoleranz ist fuer $O(\log(1/\alpha))$
solcher Bloecke gleichzeitig mit hoher
Wahrscheinlichkeit einhaltbar. Vom leeren Start ist
der Rest null. Durch Stoppen an der kleinen
Moden-2-Schwelle und Wahl einer hinreichend kleinen
festen Toleranz bleibt der Prozess im Graph-Chart.
Am ersten Treffer ist der Rest daher $o_P(1)$.
Folglich kann die Spur danach ueber ein festes
Zeitfenster dem ersten deterministischen Ast bis
beliebig nahe an den symmetrischen Sattelkreis folgen.
Die gemeinsame Phase darf dabei zufaellig sein.

## Warum der Schreiber auf dem Sattel nicht steckenbleibt

Am symmetrischen Sattelkreis sind die gemeinsame
Phase neutral, die relative Position eindimensional
instabil und alle anderen Richtungen stabil. Die
[lokalen invarianten Graphen](https://doi.org/10.1090/memo/0645)
sind hier zweimal stetig differenzierbar: Die ODE
ist glatt und die normale Kontraktion bzw. Expansion
dominiert die triviale Dynamik auf dem Kreis auch
in zweiter Ordnung. Man kann mit glatten spektralen
Projektionen entlang der Referenzdichten arbeiten
(die volle Rotation einer rauen atomaren Spur muss
nicht differenziert werden).

Sei $y$ eine signierte Koordinate quer zum
zentrumstabilen Graphen, sodass der deterministische
Drift $D y(u)G(u)=a(u)y(u)$ mit $a(u)\ge a_->0$
gilt. In Einheitsrahmen der instabilen Linie aendert
eine andere lokale Orientierung nur
das Vorzeichen; $y^2$ ist auf einem kleinen
Schlauch um den Sattelkreis definiert. Diese
Faktorisierung folgt aus Invarianz bei $y=0$
und dem einfachen positiven Eigenwert.

Die [korrigierte Rekursion](fifo_empty_ring_formation_2026-12-03.md#verstaerkter-zufallskeim)
liefert im selben Schlauch, vor Austritt, fuer die
Koordinate

$$
y_{n+1}-y_n=\alpha a_n y_n+\alpha\xi_{n+1}+O(\alpha^2),
\qquad E(\xi_{n+1}\mid\mathcal F_n)=0 .
$$

Die bedingte Varianz ist von null getrennt.
Am Sattel ist das zugehoerige lineare Testfunktional
nicht null auf masselosen Spuren. Als Testfunktion
des Kopfs ist es daher nicht konstant; auch das
Poisson-Profil $g$ des Tests ist nicht konstant.
Aus $P(x,\cdot)\ge\beta m$ folgt
$\operatorname{Var}_{P(x,\cdot)}g\ge\beta\operatorname{Var}_m g$.
Stetigkeit und Kompaktheit uebertragen das auf einen
kleinen Schlauch. Die Innovationen in dieser
Koordinate sind zugleich gleichmaessig beschraenkt.

Eine direkte Austrittsrechnung braucht keine
Annahme ueber die eingehende Groesse von $y$.
Betrachte $L_\alpha(y)=\log(\kappa\alpha+y^2)$
mit grossem festem $\kappa$. Setze $v=y^2/(\kappa\alpha)$.
Der lineare Taylorterm hat bedingten Mittelwert
$2a_n\alpha v/(1+v)+O(\alpha^{3/2})$.
Der quadratische Term ist

$$
\frac{\alpha\,E[(a_n y_n+\xi_{n+1})^2\mid\mathcal F_n]}{\kappa}
\frac{1-v}{(1+v)^2}+O(\alpha^{3/2}).
$$

Fuer $v\le1/2$ liefert der positive Varianzanteil
eine untere Schranke $c\alpha$. Fuer $v\ge1/2$
liefert sie der lineare Term, weil ein eventuell
negativer quadratischer Term durch grosses
$\kappa$ klein ist. Der kubische Taylorrest ist
$O(\alpha^{3/2})$ wegen der beschraenkten Spruenge
und der Ableitungen von $L_\alpha$.
Somit waechst der Erwartungswert von $L_\alpha$
vor dem Stopp mindestens um $c'\alpha$ pro Update.
Die Anfangsuntergrenze ist $\log(\kappa\alpha)$
und der gestoppte Wert bleibt nach oben beschraenkt.
Gestoppte Summation gibt eine erwartete langsame
Austrittszeit von hoechstens $C\log(1/\alpha)$.

## Austritt zur richtigen Form und endlicher Horizont

Der zweite Graphrest, quer zur zentrumunstabilen
Mannigfaltigkeit, kontrahiert auf denselben festen
Bloecken, solange der Prozess im Sattelschlauch ist.
Dies folgt aus der stabilen Linearisierung am
Sattelkreis und der Graphinvarianz. Waehle einen
festen kleinen Austrittsbetrag $|y|=r$, den stabilen
Schlauch und die konstante Blocktoleranz so,
dass Austrittszustaende dort im Einzugsgebiet
der zugehoerigen ausgehenden Verbindung liegen.
Man kann fuer beide Vorzeichen den gleichen Radius
verwenden. Der direkte stabile Austritt ist auf
jedem festen Vielfachen von $\log(1/\alpha)$ mit
Wahrscheinlichkeit gegen null ausgeschlossen.
Die bedingte Erwartungsschranke macht einen
spaeteren Austritt beliebig unwahrscheinlich,
wenn das Vielfache gross gewaehlt wird.

Die beiden ausgehenden Verbindungen treffen
die innere Erfolgsklasse der verschobenen Form
in weiteren festen Zeitfenstern mit hoher
Wahrscheinlichkeit. Bis dahin gilt die Kopplung
zum endlichen FIFO exakt, denn
$\alpha H/\log(1/\alpha)\to\infty$.
Zu diesem Zeitpunkt kann die rohe Masse noch
knapp kleiner als eins sein, aber der Rest
$q^n$ ist $o_P(1)$: Schon die erste Formbildung
braucht logarithmisch viele langsame Zeiteinheiten.
Fuer den anschliessenden Langzeitschritt darf man
die im Lebensdauersatz benutzte Blockabschaetzung
bereits bei teilgefuelltem Start anwenden.
Der bis zur Fuellung verbleibende Massenfehler
faellt monoton und kostet uniform $O(q^n+q^H)$
pro **langsamem Block**; die normalisierte Spur
hat pro Update Schrittgroesse $O(\alpha)$,
jedenfalls solange die Masse nahe eins ist: Bis zur
Fuellung ist der normierte Schreibanteil exakt
$\alpha/(1-q^{n+1})$, danach kommt der bekannte
Altersrand bei konstanter Masse $1-q^H$ hinzu.
Damit bleibt
jeder anschliessende Block im Erfolgsregime
der Lebensdauerschranke, auch wenn spaeter
am FIFO-Rand alte Writes entfallen.

[Bakhtins Sattelnetzwerke](https://arxiv.org/abs/0712.3952)
sind die entsprechende Analogie fuer direkt
rauschgestoerte Diffusionen. Die Rechnung hier
nutzt bedingte diskrete Poisson-Innovationen
und beansprucht nur eine logarithmische
Zeitordnung, kein exaktes Austrittsgesetz.
Die [festen Kontrollen](../../tests/test_fifo_empty_to_relative_shape.py)
pruefen die skalare Log-Schranke, die
Varianzuntergrenze und den Massenuebergang ohne Zielbahn.

**Grenze.** Bildung und Lebensdauer des relativen
Musters sind jetzt im selben Regime verknuepft.
Der vorgegebene Ring und die einheitliche
Besuchsverteilung eines Schreibers bleiben
wesentlich. Zwei autonome Knoten, eine Kraft
im offenen Raum oder eine quantenmechanische
Beschreibung folgen daraus nicht.
