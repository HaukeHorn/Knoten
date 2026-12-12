# Ein-Schreiber-Grobkoernung bei langsamem Vergessen

Stand: 2026-12-01. Analytischer Referenzgrenzwert fuer die
[Paarfrage](../../docs/status/project_priorities.md). Die periodische
Box ist eine deklarierte Vergleichsgeometrie, kein hergeleiteter Raum.
Ein Schreiber, keine eingesetzte Paar- oder Feldregel.

## Ein kontrollierter Abschluss fuer die langsame Spur

Auf einem festen flachen Torus sei $K$ ein glatter gerader periodischer
Kernel, etwa die Periodisierung der nativen Gaussmischung. Sei $m$ das
normierte Haarmass. Die volle alte Spur $\mu_n$ habe Gesamtmasse eins
(eine feste native Masse ist in $\eta$ absorbiert). Der Kopf wird mit
dem alten Readout fortgeschrieben und danach abgelegt:

$$
X_{n+1}=X_n-\eta\nabla(K*\mu_n)(X_n)+\varepsilon\xi_{n+1},\qquad
\mu_{n+1}=(1-\alpha)\mu_n+\alpha\delta_{X_{n+1}}.
$$

Kopfpositionen sind periodisch, $\xi_n$ sind unabhaengige
Standardgaussvektoren, $\varepsilon>0$ und $\eta$ bleiben fest.
Das ist kein gleichzeitiger Euler-Zeitschrittgrenzwert fuer den Kopf.
Friere $\mu$ ein. Der so definierte Kopf-Uebergang $P_\mu$ besitzt
genau ein stationaeres Gesetz $\pi_\mu$.

**Grenzwert.** Fuer $t=n\alpha$ konvergiert die interpolierte
Spur, gleichmaessig auf jedem festen langsamen Zeitintervall in
$W_1$ in Wahrscheinlichkeit, zur Loesung von

$$
\dot\mu_t=\pi_{\mu_t}-\mu_t.
$$

Der Start ist ein gefuellter Wahrscheinlichkeitszustand
(Anfangsspuren duerfen in $W_1$ gegen diesen Start konvergieren).
Dieser Abschluss folgt aus der Ablage eines einzigen Kopfes,
nicht aus einem angenommenen Dichtemittel vieler Schreiber.
Die rechte Seite ist global; sie beschreibt die stationaere
Besuchsverteilung der eingefrorenen Spur, nicht einen raeumlich
lokalen Wellenoperator.

**Beweis.** Die periodische Gaussdichte hat relativ zu $m$ ein
positives Minimum $\beta$. Verschiebung des Mittels aendert dieses
Minimum nicht, also $P_\mu(x,\cdot)\ge\beta m$ uniform in $x,\mu$.
Die Totalvariation zweier Gaussgesetze mit gleichem Rauschen
ist hoechstens ihr Mittelwertabstand geteilt durch
$\sqrt{2\pi}\varepsilon$; Periodisierung kann sie nicht vergroessern.
Setze $c=|\eta|\operatorname{Lip}(\nabla K)/(\sqrt{2\pi}\varepsilon)$.
Die Uebergaenge unterscheiden sich demnach hoechstens um
$cW_1(\mu,\nu)$, und Invarianz und Kontraktion ergeben
$\|\pi_\mu-\pi_\nu\|_{\rm TV}\le(c/\beta)W_1(\mu,\nu)$.
Folglich ist $\pi$ auch in $W_1$ Lipschitz-stetig, mit Konstante
$\ell=\operatorname{diam}(\mathbb T^d)c/\beta$. Die milde Form
$\mu_t=e^{-t}\mu_0+\int_0^t e^{-(t-s)}\pi_{\mu_s}\,ds$
liefert die eindeutige Wahrscheinlichkeitsloesung.

Fuer einen festen Lipschitz-Test $f$ loese
$(I-P_\mu)g_\mu=f-\pi_\mu f$. Modulo Konstanten ist $P_\mu$
in Oszillationsnorm um den Faktor $1-\beta$ kontrahierend.
Sein Resolvent ist gleichmaessig beschraenkt; die
Resolventenidentitaet und die Uebergangsschranke machen
$g_\mu$ mit einem festen Nullpunkt Lipschitz in $\mu$ in
Supremumsnorm. Dasselbe gilt fuer $h_\mu=P_\mu g_\mu$.
Die Abweichung einer tatsaechlichen Ablage vom eingefrorenen Mittel ist

$$
f(X_{n+1})-\pi_{\mu_n}f
=\bigl[g_{\mu_n}(X_{n+1})-h_{\mu_n}(X_n)\bigr]
 +h_{\mu_n}(X_n)-h_{\mu_n}(X_{n+1}).
$$

Der erste Term ist eine beschraenkte Martingaldifferenz; der zweite
teleskopiert bis auf die langsame Aenderung von $\mu_n$.
Denn $W_1(\mu_{n+1},\mu_n)\le\alpha\operatorname{diam}(\mathbb T^d)$.
Nach Multiplikation mit $\alpha$ bleibt der Teleskoprest
$O(\alpha)$ auf festen Zeitintervallen. Die maximale
Martingalsumme ist fuer festes $f$ von Ordnung $\sqrt\alpha$
in $L^2$. Ein endliches Supremumsnormnetz der am Nullpunkt
normierten 1-Lipschitz-Tests existiert per Kompaktheit.
Die Testfehler jenseits des Netzes sind auf fester Zeit durch
dessen Maschenweite kontrolliert. So verschwindet der gesamte
masselose Ablagefehler in der dualen Lipschitz-Norm in
Wahrscheinlichkeit. Zeitinterpolation und Gronwall mit der
$W_1$-Lipschitz-Schranke fuer $\pi$ schliessen den Beweis.

Fuer gefuellte native FIFO-Fenster mit $q=1-\alpha$ und
$\alpha H\to\infty$ folgt derselbe Grenzwert. Die rohe Masse
ist $1-q^H$; in der nur zur Auswertung normierten Spur erscheint
pro Schritt ein Zusatzterm
$\alpha q^H(\delta_{X_{n+1}}-\delta_{X_{n-H+1}})/(1-q^H)$.
Der native Kopf behielt dabei den Faktor $1-q^H$ im Gain.
Beide Abweichungen liefern in der obigen langsamen Rechnung
$O(q^H/(1-q^H))$, gleichmaessig auf festen Zeitintervallen.
Ein leerer Start, ein endliches $\alpha H$ und verschwindendes
Kopfrauschen sind andere Grenzfaelle.

## Was die Spur bilden kann und was nicht

Die uniforme Spur $m$ ist ein Gleichgewicht. Bei $\ell<1$
fallen Abstaende zu $m$ nach der milden Gleichung wenigstens
wie $e^{-(1-\ell)t}$. Unter dieser hinreichenden Schranke
gibt es keine dauerhaft nichtuniforme stationaere Paarspur.
Oberhalb kann eine Mode wachsen: Fuer $k\ne0$ sei
$\widehat K(k)=\int K(x)e^{-ik\cdot x}m(dx)$ und
$p_k=\exp(-\varepsilon^2|k|^2/2)$. Die erste Variation
des Kopf-Pushforwards von $m$ in Richtung $\nu$ ist in Mode
$k$ gleich $-\eta p_k |k|^2\widehat K(k)\widehat\nu(k)$.
Auf masselosen Stoerungen invertiert die geometrische
Mischschranke $I-P_m^*$; auf Mode $k$ ist dessen Faktor $1-p_k$.
Dies ergibt den exakten linearen Exponenten der langsamen Spur:

$$
\lambda_k=-1-\frac{\eta |k|^2\widehat K(k)}
                       {e^{\varepsilon^2|k|^2/2}-1}.
$$

Er ist reell und liefert damit um den uniformen Zustand
Wachstum oder Relaxation, keine lineare Welle. Ein rein
attraktiver periodischer Gauss mit $\widehat K(k)<0$
hat fuer jede feste Nichtnullmode die entsprechende positive
Gain-Schwelle. Lineares Wachstum einer Dichtemode beweist
weder nichtlineare Saettigung noch zwei getrennt praeparierbare
Traeger. Den stationaeren Kopf hier durch eine Gibbs-Verteilung
der kontinuierlichen Diffusion zu ersetzen wuerde den Nenner
faelschlich durch $\varepsilon^2|k|^2/2$ ersetzen.

## Warum die Box nicht einfach wachsen darf

Schon im Kontrollfall $\eta=0$, $X_0=0$, $\mu_0=\delta_0$
auf einer Box mit Kantenlaenge $L_\alpha$ gilt exakt
$E[e^{-ik\cdot X_j}]=p_k^j$. Entrolle die Spurrekursion fuer
die erste Fouriermode $|k|=2\pi/L_\alpha$. Im Grenzfall
$\varepsilon^2 |k|^2/(2\alpha)\to b<\infty$ ist bei
$n\alpha\to t>0$

$$
E[\widehat\mu_n(k)]\longrightarrow
e^{-t}+\int_0^t e^{-(t-s)}e^{-bs}\,ds.
$$

Der festperiodische Abschluss mit vollstaendig gemitteltem
Kopf haette nur $e^{-t}$ geliefert. Das ist eine endliche
Abweichung in der ersten Fouriermode der auf die Einheitsbox
umskalierten Spur. Schon ohne Kopplung muss man also die
Kopfmischzeit gegen die Vergessenszeit kontrollieren, bevor
man den Abschluss auf eine wachsende Box uebertraegt.
Keine Aussage ueber den ungebundenen Raum oder die Gravitation
folgt aus diesem Torusgrenzwert.

**Vergleich und Entscheidung.** [Benaim, Ledoux und Raimond, Abschnitt 3](https://libra.unine.ch/server/api/core/bitstreams/143abea0-7455-4094-965b-5c28b61dfe42/content)
erhalten die verwandte Mittelungsdynamik fuer zeitgemittelte
kontinuierliche selbstwechselwirkende Diffusionen; die ODE-Form
ist nicht neu. [Du et al., Gleichung (4)](https://arxiv.org/html/2311.11428v3)
verwenden exponentielle Zeitgewichtung in einer kontinuierlichen
Diffusion. Hier sind der eingefrorene **diskrete** Kopf, die
native FIFO-Trunkierung und die Grenze beim Boxwachstum explizit.
Der [bisherige Vielkopf-Dichtevergleich](collective_fifo_screening_2026-11-21.md)
setzt dagegen einen Dichteabschluss voraus. Die
[festen Kontrollen](../../tests/test_fifo_slow_memory_averaging.py)
pruefen den diskreten Spektralfaktor und die wachsende Box
ohne Modelltrajektorien. Der kompakte Grenzwert ist ein
abgeleiteter klassischer Kandidat, kein Paar- oder Wellenbefund.
