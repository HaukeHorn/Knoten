# Ladungsgebundene Stabilitaet des rotierenden 3D-Referenztraegers

Stand: 2026-12-06. Analytischer Anschluss an die
[rotierende Vergleichsloesung](shared_memory_rotating_carrier_2026-12-06.md).
Keine Simulation, kein neuer Kernel und kein Nachweis fuer den nativen FIFO.

**Ergebnis.** Auf derselben Profilfamilie gibt es zwei verschiedene
Befunde. Nahe der oberen Frequenzkante besitzt das vollstaendige
Feld-Speicher-System eine exponentiell wachsende radiale Mode.
In mindestens einem offenen tiefer gelegenen Frequenzintervall ist
die Energie bei gleicher Gesamtladung dagegen ein striktes lokales
Minimum modulo Lage und gemeinsamer Phase. Existenz allein entscheidet
das Vorzeichen nicht. Der Befund am Minimum ist energetisch, kein
Beweis globaler nichtlinearer Wohldefiniertheit.

## Das Ladungskriterium im vollen Modell

Schreibe $\psi=(f,p)$ fuer die reellen Amplituden der beiden
gemeinsam rotierenden Felder, $I=\|\psi\|_2^2$ und $Q(\omega)=\omega I$.
Die Dynamik des lokalen Speichers wird in der Stoerung nicht eingefroren.
Parallel und quer zur internen Phase seien $L_+$ bzw. $L_-$ die
Operatoren der zweiten Variation der raeumlichen Energie abzueglich
$\omega^2\|U\|_2^2/2$ fuer die Konfiguration $U$ am Profil $\psi$.
In jedem Block hat der Speicher diagonal den strikt positiven
Faktor $D=\Omega^2-\omega^2$. Quadratische Ergaenzung liefert im
$u$-Anteil die Schur-Komplemente

$$
S_+=-c^2\Delta+A_z+3 B_z f^2+5 C_z f^4,\qquad
S_-=-c^2\Delta+A_z+B_z f^2+C_z f^4 .
$$

Das ist eine Aussage ueber die quadratischen Formen, keine
adiabatische Elimination der Stoerungsdynamik. $S_- f=0$ mit $f>0$
gibt per Grundzustandstransformation Nichtnegativitaet und den
einfachen Phasenkern. Fuer $S_+$ liefern
[Killip, Oh, Pocovnicu und Visan, Abschnitt 2](https://arxiv.org/abs/1409.6734)
nach derselben Skalierung genau eine negative radiale Richtung, keinen
radialen Nullmodus und ausserhalb des radialen Sektors nur die
Translationsnullmoden. $A_z>0$ und $D>0$ ergeben in beiden Bloecken
eine positive Luecke vom Nullraum zum positiven Spektrum: Der
reduzierte Schroedinger-Operator ist am Unendlichen strikt positiv,
und die quadratische Ergaenzung ist eine beschraenkte, invertierbare
Transformation auf $H^1\times L^2$ und auf $L^2\times L^2$.

Fuer eine beliebige Konfiguration $U=(u,m)$ und Geschwindigkeit $P$
gilt $Q=\langle JU,P\rangle$, mit $J$ als gleichzeitiger
Vierteldrehung beider Felder. Bei festem $Q_0$ ist die kleinste
kinetische Energie $Q_0^2/(2\|U\|_2^2)$; Abweichungen von der
minimierenden Geschwindigkeit tragen ein positives Quadrat bei.
Die zweite Variation der verbleibenden Energie bei $Q_0=Q(\omega)$
ist daher quer $L_-$ und parallel

$$
M_0=L_++4\omega^2 P_\psi,\qquad
P_\psi a=\psi\,\langle\psi,a\rangle/I .
$$

Auf dem radialen Unterraum ist $L_+$ invertierbar und
$L_+\partial_\omega\psi=2\omega\psi$. Folglich
$Q'(\omega)=I+4\omega^2\langle\psi,L_+^{-1}\psi\rangle$.
Der Rang-eins-Zusatz entfernt die einzige negative Richtung genau
bei $Q'(\omega)<0$: Die Hilfsblockform mit Diagonale
$(L_+,-I/(4\omega^2))$ und Kopplungsvektor $\psi$ ergibt nach
Elimination entweder $M_0$ plus eine negative Skalarrichtung oder
$L_+$ plus den Skalar $-Q'(\omega)/(4\omega^2)$.
Bei $Q'<0$ ist $M_0$ somit strikt positiv im radialen Sektor.
Die nicht-radialen Richtungen sind vom Zusatz unberuehrt. Zusammen
mit der positiven kinetischen Restenergie ergibt das die lokale
Koerzivitaet bis auf Phase und Translation und damit das behauptete
Minimum auf der Ladungsflaeche. Dies ist das Festladungsargument im
Sinn von [Grillakis, Shatah und Strauss](https://doi.org/10.1016/0022-1236(87)90044-9),
ohne einen Satz zur globalen Feldentwicklung zu importieren.

## Welche Frequenzen bestehen den Test?

Sei $(\omega_\ell,\omega_*)$ die Existenzkomponente, die an die obere
Kante $\omega_*=\sqrt{z_*}$ anschliesst. Sie endet unten bei
$\nu=A_z C_z/B_z^2=3/16$, noch vor der ersten Nullstelle von $B_z$
bei sinkender Frequenz: $B_z$ wechselt sein Vorzeichen, waehrend
$A_z,C_z$ positiv bleiben, und $\nu$ divergiert dort. Am unteren Rand
sind also die Skalierungsfaktoren zum kubisch-quintischen Profil
endlich und von null getrennt. Dessen $L^2$-Masse divergiert fuer
$\nu\uparrow3/16$ (Satz 2.2(v) der zitierten Arbeit). Damit divergiert
auch $Q(\omega)$ fuer $\omega\downarrow\omega_\ell$, obwohl es im
Inneren endlich und glatt ist. Nach dem Mittelwertsatz gilt
$Q'<0$ irgendwo und durch Stetigkeit in einem offenen Intervall.
Es ist keine Frequenzsuche noetig, um dieses Intervall nachzuweisen;
seine Lage ist damit noch nicht numerisch bestimmt.

An der oberen Kante $\nu\downarrow0$ gibt Abschnitt 2.4 derselben
Arbeit ein analytisches Profil nach der Skalierung
$P_\nu(x)=\sqrt{\nu}\,\widetilde P_\nu(\sqrt{\nu}\,x)$.
Weil $A_z$ dort transversal null wird und $B_z,C_z,D$ strikt von null
getrennt bleiben, hat $Q$ die Form $\nu^{-1/2}F(\omega)$ mit
$F(\omega_*)>0$ und glattem $F$. Die aus $p^2$ stammenden
hoeheren Amplitudenmomente sind im Faktor regulaer, denn
$\|f\|_4^4=O(\nu^{1/2})$ und $\|f\|_6^6=O(\nu^{3/2})$.
Da $\nu'(\omega_*)<0$, folgt $Q'>0$ nahe der oberen Kante.
Das zeigt ein echtes Wachstum, nicht nur einen Energiesattel:

Fuer eine radiale Stoerung $e^{\lambda t}(a,b)$ mit $\lambda>0$
in Phase und Gegenphase sind die linearen Gleichungen
$(L_++\lambda^2)a-2\omega\lambda b=0$ und
$(L_-+\lambda^2)b+2\omega\lambda a=0$. Elimination von $b$ ergibt

$$
M(\lambda)=L_++\lambda^2+4\omega^2\lambda^2(L_-+\lambda^2)^{-1}.
$$

Dank der positiven Luecke von $L_-$ geht der Zusatz fuer
$\lambda\downarrow0$ in Norm gegen $4\omega^2P_\psi$.
Bei $Q'>0$ ist $M_0$ radial negativ in einer Richtung. Der
unterste Eigenwert von $M(\lambda)$ muss deshalb durch null gehen,
da $M(\lambda)$ mit $\lambda^2$ monoton waechst und fuer grosse
$\lambda$ positiv ist. Null liegt beim Durchgang unter dem
wesentlichen Spektrum: $L_+$ ist auf einem Unterraum endlicher
Kodimension bereits positiv mit Luecke, und der ganze Zusatz fuer
$\lambda>0$ ist nichtnegativ. Somit existiert eine radiale Mode
mit $\lambda>0$. Ihre lineare Ladungsaenderung ist null, weil die
Ladung erhalten bleibt.

## Konsequenz fuer den Paartest

Der bisherige algebraische Beispielpunkt $z=49/100$ wird durch die
Randargumente nicht klassifiziert. Ein kuenftiger Paartest muesste
zwei separat vorbereitete Traeger aus einem nachgewiesenen
koerziven Bereich verwenden und zeigen, dass Form und lokale
Ladung waehrend des Austauschs messbar bleiben. Die vorhandene
Ladung ist global erhalten; eine Einzelstruktur kann dennoch Ladung
an Wellen abgeben. Kein Paar, keine Emergenz aus FIFO und keine
gravitative oder quantenmechanische Kopplung sind hiermit gezeigt.

Der [Kurzzeit-Paarvergleich](shared_memory_rotating_pair_flux_2026-12-06.md)
leitet Ladungs- und Impulsfluesse fuer ueberlappende Anfangsprofile
her. Die streng getrennte Praeparation bei vollstaendig unveraendertem
B bleibt offen.
