# Die native Spur verlaesst den Ring nicht als lokalisierter Traeger

Stand: 2026-12-03. Transferpruefung des
[Zweikoordinaten-Befunds](fifo_two_coordinate_ring_response_2026-12-03.md)
zu grossen periodischen Boxen. Ein Schreiber,
unveraenderte physikalische Kernelbreiten, feste Gesamtmasse,
keine Zielbahn und kein Parameterscan.

## Das Ergebnis betrifft den nativen Prozess, nicht nur den Mittelwert

Sei $d\ge3$ und $L$ die Kantenlaenge einer periodischen Box.
Periodisiere einen festen euklidischen Gausskernel bzw. eine
feste endliche Gaussmischung $K$ durch Summieren der Bilder,
ohne eine zusaetzliche Verstaerkung mit $L$.
Gain $\eta$, nichtentartetes isotropes Gaussrauschen
$\varepsilon>0$ und die gesamte moegliche Spurmasse bleiben fest
(letztere auf eins skaliert). Die native Rohspur verwendet
die Gewichte $\alpha q^j$, $q=1-\alpha$, ohne Nachnormierung.

Schreibe $\mu_n^{\rm neu}$ fuer die seit Start geschriebenen,
noch gespeicherten Marken. Fuer jeden festen physischen Radius
$R>0$ gilt im **beliebigen gemeinsamen Grenzgang**
$\alpha\downarrow0$, $L\uparrow\infty$:

$$
\sup_{n,H,\,\mathrm{Start}}
 E\left[\left(\sup_z\mu_n^{\rm neu}(B_R(z))\right)^2\right]
\ \longrightarrow\ 0 .
$$

Der Start darf lokal vorbereitete alte Marken enthalten,
mit Gesamtmasse hoechstens eins gemaess der rohen Ablage.
Der innere Supremumswert laesst auch Zentren zu, die erst nach
Beobachtung gewaehlt werden. Der aeussere Supremumswert gilt
fuer deterministische Beobachtungszeiten; er behauptet nicht
gleichzeitige Kontrolle ueber beliebig viele Zeiten bei festem
$L$ und $\alpha$. Auf jedem festen langsamen Zeitfenster folgt
die entsprechende zeitlich uniforme Konvergenz in Wahrscheinlichkeit,
da sich die Rohspur pro Update um hoechstens $3\alpha$ in
Totalvariation aendert.

Vom leeren Start entsteht in diesem Grenzgang also **kein**
neu regenerierter Kern mit festem Mindestgewicht in festem
Radius, und damit auch kein solches Paar. Bei gefuelltem
Start kann altes lokales Gewicht voruebergehend bleiben;
sein Beitrag ist hoechstens $q^n$. Das Resultat verbietet
keine mit der Box wachsenden Muster, keine Readouts
mit verschwindendem Gewicht und keine anderen
Kopplungs-, Kernel- oder Rauschskalierungen.

## Ein eingefrorener Kopf kann nicht lokal gebunden bleiben

Zuerst fixiere die gelesene Rohspur $\nu$ mit Masse
hoechstens eins. Fuer feste $R$ wird der erwartete **Anteil**
der naechsten $N$ Besuche in irgendeiner Kugel $B_R(z)$
uniform ueber $\nu$ und den Startkopf klein, sobald
sowohl $L$ als auch $N$ gross sind. Hier muss die
Mischzeit der ganzen Box nicht kontrolliert werden.

Andernfalls gibt es Folgen $L_i,N_i\to\infty$,
Spuren und Startkoepfe mit einem lokalen Besuchsanteil
von mindestens $c>0$. Zentriere jede Box auf den
behaupteten Kugelmittelpunkt und nutze fundamentale
Wuerfel. Sowohl die eingefrorenen Spuren $\nu_i$
als auch die gemittelten Besuchsgesetze $\pi_i$
des $N_i$-Blocks besitzen vage Teilgrenzen
$\nu_\infty,\pi_\infty$ von Masse hoechstens eins.
Ein glatter kompakt getragener Test, der auf
$B_R(0)$ mindestens eins ist, zeigt $\pi_\infty\ne0$.
Die Besuchsgesetze sind bis $O(1/N_i)$ invariant,
weil ein weiterer Schritt nur zwei Randterme
der Zeitsumme auswechselt.

Fuer einen kompakt getragenen Test $f$ konvergiert
der eingefrorene Uebergang angewandt auf $f$ auf
Kompakta gegen die Kopfregel mit $\nu_\infty$ auf
$\mathbb R^d$. Verschobene Kernelbilder verschwinden
auf Kompakta; jenseits eines grossen Quellradius
ist der Gaussgradient uniform klein. Ausserdem
kann ein weit vom Testtraeger entfernter Kopf
den Test nur nach einem grossen Gausskick treffen:
Die Drift ist uniform beschraenkt und der
periodische Abstand zum Boxzentrum stimmt im
zentrierten Wuerfel mit der euklidischen Norm ueberein.
Der Test nach einem Schritt verschwindet daher uniform
im raeumlichen Tail, auch bei Wrapping.
Dies erlaubt, die angenaeherte Invarianz in die
vage Grenze mitzunehmen, **ohne** Erhalt der
Gesamtmasse vorauszusetzen.

Normieren von $\pi_\infty$ ergaebe eine stationaere
Wahrscheinlichkeit fuer die offene eingefrorene
Kopfregel mit endlicher Quellmasse. Das widerspricht
dem [Fluchtbeweis in $d\ge3$](fifo_open_space_slow_forgetting_2026-12-01.md#ein-eingefrorener-endlicher-speicher-bindet-den-kopf-nicht).
Also ist der behauptete lokale Besuchsanteil nicht
moeglich. Dieselbe Rechnung mit stationaeren
Kopfgesetzen statt Zeitmitteln schliesst lokale
Mindestmasse fuer deren grosse Box aus. Insbesondere
sind alle Fixpunkte des gemittelten Spurabschlusses
in diesem Sinn delokalisiert.

## Vom eingefrorenen Block zur tatsaechlich geschriebenen Spur

Sei $\omega>0$ eine beliebige Toleranz. Waehle zuerst
eine feste Blocklaenge $N$ und eine minimale Boxgroesse,
fuer die der eben bewiesene eingefrorene Besuchsanteil
in Kugeln vom Radius $2R$ hoechstens $\omega$ ist.
Im nativen Prozess unterscheidet sich die Rohspur
innerhalb des Blocks um hoechstens $3N\alpha$ vom
Blockstart. Das folgt direkt aus multiplikativer
Alterung, frischer Ablage und optionalem Randverlust.
Bei gleichem Kopf und gleicher bis dahin
ausgegebener Folge verschiebt sich der bedingte
Gaussmittelwert daher hoechstens um $C N\alpha$;
die Totalvariation pro Schritt ist hoechstens
dieser Abstand geteilt durch $\sqrt{2\pi}\varepsilon$.
Periodisierung vergroessert sie nicht.
Aufsummieren ueber den Block gibt einen Fehler
$C N^2\alpha$ fuer den normierten Besuchsanteil.
Die Schranke ist bedingt auf **jede** alte
Historie und uniform fuer $H$.

Nun sei $w_i$ das aktuelle Gewicht des bei $i$
abgelegten, noch behaltenen neuen Orts $X_i$.
Fuer jedes feste $n$ gilt

$$
\left(\sup_z\mu_n^{\rm neu}(B_R(z))\right)^2
\le
\sum_{i,j}w_i w_j\,
       \mathbf1_{\{d_L(X_i,X_j)\le2R\}}.
$$

Die rechte Seite erfasst auch eine Konzentration,
deren Mittelpunkt nicht vorab bekannt ist.
Die Diagonale kostet hoechstens $\alpha$.
Fuer $i<j$ ist das Kugelzentrum $X_i$ nach dem
fruehen Write bekannt. Teile die spaeteren
Writes $j$ in volle $N$-Bloecke und einen Rest.
Innerhalb eines vollen Blocks unterscheiden
sich die geometrischen Gewichte um hoechstens
den Faktor $q^{-(N-1)}$. Bei gegebener Vergangenheit
ist die erwartete gewichtete Besuchszahl daher
hoechstens die Blockmasse mal
$q^{-(N-1)}(\omega+C N^2\alpha)$.
Der Rest kostet hoechstens $N\alpha$.
Da die Gewichte zusammen hoechstens eins sind,
ergibt sich uniform in Zeit, Horizont und Start

$$
E\left[\sup_z\mu_n^{\rm neu}(B_R(z))^2\right]
\le
\alpha+2q^{-(N-1)}(\omega+C N^2\alpha)+2N\alpha.
$$

Fuer jede Toleranz bleiben $N$ und die minimale
Boxgroesse fix, bevor $\alpha\to0$ geht.
Danach kann $\omega$ beliebig klein sein.
Das ist der Grund, warum **keine** Verknuepfung
zwischen Boxgroesse, Vergessensrate und Horizont
noetig ist. Auf einem festen langsamen
Zeitfenster beschraenken ein festes Zeitgitter
und die pro-Write-Aenderung auch das
Maximum zwischen seinen Gitterpunkten.

**Direkter offener Raum.** Der gleiche Beweis
gilt ohne Box auf $\mathbb R^d$, $d\ge3$.
Fuer die eingefrorenen Bloecke rezentrisiert
man nur Kugel und Masse, ohne periodische
Bilder. Die vage Teilgrenze aus $N\to\infty$
liefert wieder den Widerspruch zur fehlenden
stationaeren Kopfverteilung. Blockvergleich
und Abstandspaare bleiben unveraendert. Damit
verschwindet lokale Masse der neuen Writes
bei $\alpha\to0$ auch direkt im offenen Raum,
uniform ueber deterministische Beobachtungszeiten
und nicht nur auf der einzelnen Vergessensskala.

## Welcher Modellwechsel waere ueberhaupt sichtbar?

Bei Gleichverteilung hat ein Fouriermodus in der
gemittelten Gleichung einen Rueckkopplungsfaktor
von Betrag hoechstens
$2|\eta|\|K\|_{L^1(\mathbb R^d)}/(\varepsilon^2 L^d)$:
Das periodische Fourierintegral gegen Haarmass
liefert $L^{-d}\widehat K(k)$ und der Faktor
$|k|^2/(e^{\varepsilon^2|k|^2/2}-1)$ ist
hoechstens $2/\varepsilon^2$.
Schon die lineare Aktivierung wuerde bei festen
Kernel- und Rauschparametern eine wachsende
Speichermasse oder Kopplung verlangen.
Das waere eine neue Skalierungsannahme, kein
aus dem Ring ererbter Traeger.

Rezentrieren und Pruefen eines verschwindenden
lokalen Massenanteils ist strukturell mit
[Lions' Konzentrationsfunktion](https://www.sciencedirect.com/science/article/pii/S0294144916304280)
verwandt. Hier folgt die Aussage aus einem
nichtstationaeren FIFO und eingefrorener
Kopfflucht; kein Variationsminimierer wird
vorausgesetzt. Die
[festen Kontrollen](../../tests/test_fifo_large_box_delocalization.py)
pruefen die Abstandspaarung, den Altersrand
und die Zeitschrittbuchhaltung ohne Zielbahn.
