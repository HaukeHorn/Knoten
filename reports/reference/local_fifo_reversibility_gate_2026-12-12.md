# Verteiltes FIFO: Was geschieht mit dem aeltesten Eintrag?

Stand: 2026-12-12. Notwendiger Test fuer eine geschlossene
zeitumkehrbare Erweiterung, keine Modellwahl. Der
[mobile Paartest](fifo_mobile_pair_separation_2026-12-12.md) begrenzt
Erneuerung durch einen Schreiber. Verteilung beseitigt dieses Hindernis,
entscheidet aber noch nicht, wie die neue lokale Dynamik bilanziert wird.

## Verblassen und Zeitumkehr sind verschiedene Anforderungen

Schreibe den vollstaendigen Zustand als $H\ge2$ lokale Altersprofile
$Y=(u_0,\ldots,u_{H-1})$. Die Schreibregel laesst die alten Profile
unveraendert um einen Slot nach hinten ruecken:

$$
F(Y)=(f(u_0,\ldots,u_{H-1}),u_0,\ldots,u_{H-2}).
$$

Es gibt keinen externen Reset, Taktzustand oder Ausgang fuer den
letzten Eintrag in diesem Vertrag. Sei $J$ die Umkehr der Altersreihenfolge.
Exakte Zeitumkehr mit diesem $J$ verlangt $FJF=J$. Fixiere
$x=(u_0,\ldots,u_{H-2})$ und variiere nur den aeltesten Eintrag $a$.
Schreibe $f_x(a)=f(x,a)$ und $x^{\rm rev}$ fuer die umgekehrte Reihenfolge
von $x$. Dann ist die erste Komponente von $FJF=J$ genau

$$
f_{x^{\rm rev}}\big(f_x(a)\big)=a.
$$

Ist die Abhaengigkeit vom aeltesten Eintrag in beiden Durchlaeufen
gleichmaessig $c$-Lipschitz in derselben Norm, so folgt fuer zwei
verschiedene Eintraege $a,b$ die Bedingung
$\|a-b\|\le c^2\|a-b\|$. Es muss also $c\ge1$ gelten.
Fast-Umkehr hilft bei starkem Verblassen nicht: Werden $a,b$ jeweils
mit Normfehler hoechstens $\delta$ rekonstruiert, gilt notwendig
$2\delta\ge(1-c^2)\|a-b\|$. Diese Rechnung setzt keine Linearitaet
und keine bestimmte Raeumlichkeit der Profile voraus.

## Derselbe Test am homogenen Ruhezustand

Fuer eine allgemeinere Zeitumkehr betrachte eine glatte,
translationsinvariante lokale Regel auf $\mathbb Z^d$, mit je einem
reellen Wert pro Ort und Alter. Ein einheitlicher Ruhezustand soll
sowohl unter $F$ als auch unter einer lokalen, translationsinvarianten
Zeitumkehrinvolution $\mathcal R$ fest bleiben. Die
Fourier-Symbole $M(k)=DF(k)$ und $Q(k)=D\mathcal R(k)$ erfuellen dann
$M(k)^{-1}=Q(k)M(k)Q(k)^{-1}$. Die Determinante von $M(k)$ ist wegen
der reinen Altersverschiebung $(-1)^{H-1}p_{H-1}(k)$, wobei
$p_{H-1}(k)$ die Ableitung des neuen Writes nach dem aeltesten Profil
ist. Folglich gilt $p_{H-1}(k)^2=1$ fuer jede Mode. Insbesondere
kann eine betragsmaessig echt kleinere, mit dem Alter verblassende
Ableitung nicht die geschlossene mikroskopische Regel sein. Das
betrifft z.B. einen nur ueber $\alpha q^{H-1}$ eingehenden Altbeitrag
bei fester Ableitungsschranke und hinreichend grossem $H$.

Bei nur **einem** reellen Gesamtwert pro Ort ohne weitere Alters- oder
Stromvariable ist auch der kleinste Signalkanal eingeschraenkt:
Endliche Reichweite von Vorwaerts- und Rueckregel bedeutet, dass ihre
skalaren linearen Symbole Laurentpolynome sind, deren Produkt eins ist.
Solche Einheiten sind Monome: Waehlt man eine lineare Richtung mit
eindeutigen aeussersten Exponenten, addieren sich die beiden
Traegerbreiten im Produkt. Nullbreite erzwingt je einen Exponenten.
Das ergibt hoechstens eine starre Verschiebung mit lokalem Faktor.
Spiegelsymmetrie $x\mapsto -x$ verbietet die Verschiebung; dann gibt es
keine lineare Ausbreitung um den Ruhezustand. Die bekannte
[Gruppenring-Beschreibung linearer zellulaerer Automaten](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/stable-finiteness-of-twisted-group-rings-and-noisy-linear-cellular-automata/F7CEA17E9ED91065E5CCFA7FA3C17AD0)
liefert den algebraischen Rahmen. Das ist keine Aussage gegen
endliche nichtlineare Anregungen oder zeitlich alternierende Regeln.

## Konsequenz fuer die Modellentscheidung

Es gibt zwei unterscheidbare Auswege, ohne Paarpotential festzulegen:
Der aelteste Eintrag kann mit rekonstruierbarer Rueckwirkung intern
zirkulieren, oder er wird in eine ausdruecklich mitbilanzierte lokale
Variable abgegeben. Verblassen des **gelesenen** Ausschnitts bleibt in
beiden Faellen moeglich; es muss aus der vollstaendigen Regel folgen.
Ein pauschaler Vorzeichenwechsel oder bloss mehr skalare Schreiborte
liefert diese Rekonstruktion nicht.

Als reine Positivkontrolle fuer die erste Moeglichkeit dient die
[bekannte Zweizeitenregel von Toffoli und Margolus, Abschnitt 14.2](https://people.csail.mit.edu/nhm/cam-book.pdf#page=154):
$F(u,v)=(A(u)-v,u)$. Aus den Ausgaben laesst sich $v$ direkt herstellen.
Das ist kein Energieerhaltungssatz und kein Traegernachweis. Die zweite
Moeglichkeit entspricht dem schon separat untersuchten
[Austausch mit einem expliziten Register](fifo_reversible_carrier_2026-11-24.md),
der noch keine selbst erneuernde Praeparation liefert.

**Entscheidungskriterium.** Falls eine neue geschlossene Regel zur
Pruefung zugelassen wird, muss sie zuerst am vollstaendigen Zustand
sagen, wohin der letzte Eintrag geht, und welche lokale Bilanz sie
erhaelt. Erst danach lohnt sich der Paartest: zwei getrennt
praeparierbare, sich erneuernde Strukturen und eine Reaktion von B auf
A bei gleicher Anfangspraeparation von B. Weder Nachbarschaft und
Gitterdimension noch die mikroskopische Quantenstruktur sind hier
aus dem Memory hergeleitet.
