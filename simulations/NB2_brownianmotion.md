# NB 2: Brownian motion

```python
import numpy as np
import matplotlib.pyplot as plt
```

```{warning}
Vergeet niet naar main te gaan, te pullen, een nieuwe branch te maken vanaf main en daarin verder te werken!
```


## Recap en uitbreiding

Je hebt al gezien hoe je een botsend deeltjesmodel maakt. Je startte toen met 1 of 2 deeltjes en kan dit uitbreiden naar ~100 deeltjes. Daarbij is het logisch om gebruik te maken van classes.

Voor het maken van een simulatie van gasmoleculen in een gesloten volume zal je logischerwijs de volgende stappen doorlopen:
1. bepalen van initiële condities
2. definiëren van de deeltjes
3. definiëren van volume met randvoorwaarden
4. simulaties bestaande uit:
    - bepaling van positie van deeltjes
    - controleren op onderlinge botsingen 
    - controleren op botsingen met wanden
    - aanpassen van eigenschappen zoals totaal volume of temperatuur
    - opslaan van gegevens
    
```{note}
Alhoewel het interessant is om steeds een animatie te maken van de beweging van de deeltjes, vraagt dit veel rekentijd. Je kan ook regelmatig een plot maken om te controleren of het programma werkt zoals je verwacht.
```


### De initiële condities

In onze simulatie gaan we uit van een aantal aannames. Bij deze aannames wil je dat de simulatie een voorspellende waarde heeft voor een reëel systeem, maar ook dat de benodigde rekenkracht voor het uitvoeren van de simulatie op te brengen is. We kiezen daarom voor de volgende condities:

- Onze model heeft een beperkt en constant aantal deeltjes.
- We maken gebruik van een 2D simulatie.
- De deeltjes voelen geen onderlinge kracht en ondergaan alleen elastische botsingen.
- (tijdens simuleren) De tijdstap is voldoende klein. (d.w.z. de afgelegde weg $v_0*dt$ is klein in vergelijking met de diameter van de deeltjes, zodat we geen botsingen missen)

Hieronder geven we een aantal constanten voor onze code. Om de simulatie straks te kunnen interpreteren, vergelijken we deze eerst met een realistische situatie:

```{exercise} Lucht in een fietsband
:label: ex-recap-1

Als model gaan we uit van een deel van het volume van een fietsband die onder een druk van 10 bar staat. Laat zien dat het gemiddelde volume $V_{molecuul}$ ongeveer overeenkomt met een kubus met ribben van $1.6 \; \mathrm{nm}$ is. Het antwoord gebruik je zo direct in de code hieronder. 
```

```{solution} ex-recap-1
Uit de ideale gaswet $pV = Nk_BT$ volgt het volume per molecuul:
$$V_\text{molecuul} = \frac{V}{N} = \frac{k_B T}{p} = \frac{1.38\cdot10^{-23}\cdot 293}{10\cdot 10^{5}} \approx 4.0\cdot 10^{-27}\ \mathrm{m^3}$$
Een kubus met dit volume heeft ribben van
$$\sqrt[3]{4.0\cdot10^{-27}} \approx 1.6\cdot10^{-9}\ \mathrm{m} = 1.6\ \mathrm{nm}.$$
```

De simulatie die we gaan maken bevat maar twee dimensies. We kunnen het oppervlak per deeltje in deze simulatie daarom kiezen als het zojuist berekende $V_\text{molecuul}^{2/3}$.

Voor de gemiddelde snelheid, $v$, van een molecuul geldt dat

$$
    \frac{1}{2}m\left< v^2\right> = \frac{f}{2} k_B T.
$$

Hierbij is $m$ de massa van het deeltje, $f$ het aantal dimensies, $k_B$ de constante van Boltzmann en $T$ de temperatuur.

```{exercise} Snelheid van een gasmolecuul
:label: ex-recap-2
Laat zien dat de snelheid van een gasmolecuul bij kamertemperatuur in twee dimensies ongeveer $4\cdot 10^2 \, \mathrm{m/s}$ is.
Ook deze heb je hierna nodig.
```

```{solution} ex-recap-2
Met $f = 2$ (twee dimensies) geldt $\tfrac12 m\langle v^2\rangle = k_B T$, dus $v = \sqrt{2k_BT/m}$.
Lucht bestaat vooral uit N$_2$ en O$_2$: gemiddeld $m \approx 29\,\mathrm{u} = 29\cdot 1.66\cdot10^{-27} \approx 4.8\cdot10^{-26}$ kg. Bij $T = 293$ K:
$$v = \sqrt{\frac{2\cdot 1.38\cdot10^{-23}\cdot 293}{4.8\cdot10^{-26}}} \approx 4.1\cdot10^{2}\ \mathrm{m/s}.$$
```

```{exercise} Radius
:label: ex-recap-3
In de python cell hieronder staan enkele waarden gegeven. Het aantal deeltjes $N=40$ is beperkt, dit om de rekentijd van het model te beperken. 
```

```{solution} ex-recap-3
In de simulatie zitten $N = 40$ deeltjes in een box van $10\times10$, dus het oppervlak per deeltje is $100/40 = 2.5$ (simulatie-eenheden)$^2$. In het echt is dat $V_\text{molecuul}^{2/3} = (1.6\ \mathrm{nm})^2 \approx 2.6\ \mathrm{nm^2}$. Eén lengte-eenheid in de simulatie komt dus overeen met ongeveer $1$ nm.
Een luchtmolecuul (N$_2$) heeft een diameter van ongeveer $0.37$ nm, dus een straal van ongeveer $0.2$ nm. `RADIUS = 0.3` (≈ 0.3 nm) heeft daarmee de goede orde van grootte; de deeltjes zijn klein vergeleken met de onderlinge afstand ($\approx 1.6$), net als in een echt gas.
De snelheid `V_0 = 1` staat voor $\approx 4\cdot10^2$ m/s; één tijdseenheid is dan $1\ \mathrm{nm} / (4\cdot10^2\ \mathrm{m/s}) \approx 2.5$ ps.
```

```{exercise} DT
:label: ex-recap-4
Bekijk de waarde van `DT`. Hoe zorgt deze waaarde ervoor dat het onwaarschijnlijk is dat een botsing gemist wordt? Zet in het groene commentaar bij elke constante in welk eenheid deze wordt weergegeven.
```

**Antwoord:** `DT = 0.1 * RADIUS / V_0` betekent dat een deeltje per tijdstap $V_0\cdot DT = 0.1\,R$ aflegt: een twintigste van zijn diameter. Twee deeltjes die naar elkaar toe bewegen komen per stap hooguit $0.2\,R$ dichter bij elkaar. Ze kunnen dus nooit in één stap door elkaar heen schieten; de overlap wordt altijd gezien voordat ze voorbij elkaar zijn.

Onze simulatie modelleert dus een klein systeem zonder rekening te houden met de kracht tussen de luchtmoleculen. Je zult zien dat we toch al behoorlijk wat van de processor vragen om deze berekeningen te doen. Om een meer realistische modelsimulatie te maken is daarom een serieuze uitdaging, die veel wiskunde en programmeerervaring vraagt. Op dit ogenblik wordt dit bijvoorbeeld gevraagd bij een van de eerste opdrachten van het vak 'Computational Physics' van de master Applied Physics. 

```python tags=["NB2_init"] editable=true slideshow={"slide_type": ""}
BOX_SIZE_0 = 10                # Hoogte en lengte startvolume        [lengte-eenheid, ≈ 1 nm]
N = 40                         # Aantal deeltjes                     [-]
V_0 = 1                        # Startsnelheid van deeltjes          [snelheidseenheid, ≈ 4e2 m/s]
RADIUS = 0.3                   # Straal van moleculen                [lengte-eenheid, ≈ 1 nm]
DT = 0.1 * RADIUS / V_0        # Tijdstap om geen botsing te missen  [tijdseenheid = lengte/snelheid, ≈ 2.5 ps]
```

### Particle class
Ons `ParticleClass` definieert van een deeltje de massa $m$, snelheid $v$, positie $r$, en straal $R$. De positie moet per tijdstap bepaald worden. 

Nieuw aan `ParticleClass` zijn twee properties, nl. `momentum` en `kin_energy`. Een property is eigenlijk een variabele die samenhangt met de waarde van andere variabelen binnen de klasse. Om de interne consistentie te bewaren moet je de juiste waarde van deze variabele dus telkens afleiden en dat doe je met een functie. Zo geeft `kin_energy` de kinetische energie terug van het deeltje door die af te leiden van de variabelen `m` en `v`.

Buiten `ParticleClass` voegen we twee functies toe, die je ook al hebt gezien. De eerste heet `collide_detection` en detecteert of twee deeltjes onderling overlappen en dus botsen. De tweede heet `particle_collision` en berekent de nieuwe snelheden van de twee deeltjes ten gevolge van hun botsing.

```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
# Maken van de class
class ParticleClass:
    def __init__(self, m, v, r, R):
        """ maakt een deeltje (constructor) """
        self.m = m                         
        self.v = np.array(v, dtype=float)  
        self.r = np.array(r, dtype=float)  
        self.R = R

    def update_position(self):
        """ verandert positie voor één tijdstap """
        self.r += self.v * DT 
            
    @property
    def momentum(self):
        return self.m * self.v
    
    @property
    def kin_energy(self):
        return 1/2 * self.m * np.dot(self.v, self.v)
    
def collide_detection(p1: ParticleClass, p2: ParticleClass) -> bool:
    """ Geeft TRUE als de deeltjes overlappen """
    dx = p1.r[0]-p2.r[0]
    dy = p1.r[1]-p2.r[1]
    rr = p1.R + p2.R
    return  dx**2+dy**2 < rr**2 
    #Note: np.linalg.norm(p1.r - p2.r) < (p1.R + p2.R) had ook gekund, maar is veel langzamer. Controleer zelf!

def particle_collision(p1: ParticleClass, p2: ParticleClass):
    """ past snelheden aan uitgaande van overlap """
    m1, m2 = p1.m, p2.m
    delta_r = p1.r - p2.r
    delta_v = p1.v - p2.v
    dot_product = np.dot(delta_r, delta_v)

    # Als deeltjes van elkaar weg bewegen dan geen botsing
    if dot_product >= 0: # '='-teken voorkomt ook problemen als delta_r == \vec{0}
        return
        
    distance_squared = np.dot(delta_r, delta_r) 
    # Botsing oplossen volgens elastische botsing in 2D
    p1.v -= 2 * m2 / (m1 + m2) * dot_product / distance_squared * delta_r
    p2.v += 2 * m1 / (m1 + m2) * dot_product / distance_squared * delta_r
```

### Volume en randvoorwaarden

Voor het volume maken we gebruik van het oppervlak van een `pyplot`, net zoals we dat in de vorige werkbladen gedaan hebben. Daar is op dit ogenblik niets anders voor nodig dan een functie die de deeltjes laat botsen met de wanden.

Je hebt hiervoor al een voorbeeld van gezien, maar hieronder gebruiken we een andere vorm. Als je code ontwikkelt is het zaak om regelmatig en structureel te controleren of je code klopt. Het maakt daarbij niet uit of de code door jezelf is gemaakt, door een ander (zoals de docent) is aangeboden of van een generatieve AI komt. Hoe langer je code toevoegt zonder een controle uit te voeren hoe groter de kans is dat je fout op fout stapelt en niet meer kan traceren wat er precies mis is. 

We maken gebruik van een truc die in veel simulaties wordt gebruikt: we maken gebruik van periodieke randvoorwaarden. In dit geval wil dit zeggen dat een deeltje dat botst met de wand aan de ene kant van het volume, aan de andere kant verschijnt met exact dezelfde snelheid. Op deze manier verandert de snelheid van een deeltje niet bij het botsen met de wand en blijven alle behoudswetten gelden. Die behoudswetten kunnen we straks goed controleren.

```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
def box_collision(particle: ParticleClass):
    ''' botsing met wanden geeft periodieke randvoorwaarden '''
    for i in range(2):
        if particle.r[i] > BOX_SIZE_0 / 2:
            particle.r[i] -= BOX_SIZE_0 
        elif particle.r[i] < -BOX_SIZE_0 / 2:
            particle.r[i] += BOX_SIZE_0
```

### Maken van de simulatie

Nu dat we alle benodigde functies hebben, kunnen we ze in de juiste structuur zetten om de simulatie uit te voeren.


#### Bepaling positie deeltjes

Eerst moeten we alle deeltjes aanmaken en de startwaardes van hun variabelen invoeren:


```{exercise}
:label: ex-recap-5
Leg uit dat d.m.v. onderstaande code de deeltjes allemaal dezelfde snelheid hebben en uniform verdeeld zijn over de box.
```

```{solution} ex-recap-5
**Snelheid:** $v_x$ wordt willekeurig gekozen tussen $-V_0$ en $V_0$. Daarna wordt $v_y = \pm\sqrt{V_0^2 - v_x^2}$ gekozen (met een willekeurig teken). Dan geldt voor elk deeltje $|\vec v| = \sqrt{v_x^2 + v_y^2} = V_0$: allemaal dezelfde snelheid, alleen een andere richting.

**Positie:** `np.random.uniform(-BOX_SIZE_0/2 + RADIUS, BOX_SIZE_0/2 - RADIUS, 2)` geeft twee getallen ($x$ en $y$) die elk uniform (met gelijke kans) over de box verdeeld zijn. De marge van één straal zorgt dat geen deeltje half buiten de box begint.

*Opmerking:* `particles.clear` mist haakjes en doet dus niets; `particles.clear()` maakt de lijst echt leeg. Daarnaast zijn de *richtingen* niet helemaal uniform verdeeld, omdat $v_x$ uniform is gekozen en niet de hoek.
```

```python tags=["NB2_init"] editable=true slideshow={"slide_type": ""}
def create_particles(particles):
    ''' Leegmaken en opnieuw aanmaken van deeltjes '''
    particles.clear()                # met haakjes, anders wordt de lijst niet leeggemaakt
    for i in range(N):
        vx = np.random.uniform(-V_0, V_0)
        vy = np.random.choice([-1, 1]) * np.sqrt(V_0**2 - vx**2)        
        pos = np.random.uniform(-BOX_SIZE_0/2 + RADIUS, BOX_SIZE_0/2 - RADIUS, 2)
        particles.append(ParticleClass(m=1.0, v=[vx, vy], r=pos, R=RADIUS))
```

#### Controleren op onderlinge botsingen

Om de botsingen van alle deeltjes goed te verwerken moeten we controleren welke paren deeltjes met elkaar moeten botsen en deze botsingen één keer uitvoeren. 


```{exercise}
:label: ex-recap-6
Leg uit hoe er in onderstaande code wordt voorkomen dat de botsing tussen twee deeltjes dubbel wordt uitgevoerd.
```

```{solution} ex-recap-6
De binnenste lus begint bij `j = i+1`. Daardoor wordt elk paar deeltjes maar één keer bekeken: het paar (3, 7) komt wel voor, maar (7, 3) niet, en een deeltje wordt nooit met zichzelf vergeleken. Zo wordt elke botsing in één tijdstap maar één keer uitgevoerd.

Extra beveiliging zit in `particle_collision`: als de deeltjes al van elkaar af bewegen (`dot_product >= 0`) gebeurt er niets. Deeltjes die na een botsing nog even overlappen, botsen in de volgende tijdstap dus niet opnieuw.
```

```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
def handle_collisions(particles):
    """ alle onderlinge botsingen afhandelen voor deeltjes in lijst """
    num_particles = len(particles)
    for i in range(num_particles):
        for j in range(i+1, num_particles):
            if collide_detection(particles[i], particles[j]):
                particle_collision(particles[i], particles[j])
```

#### Controleren op botsingen met wanden

Voor het bepalen of deeltjes botsen met de wanden maken we gebruik van de functie die we net hebben aangepast.

```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
def handle_walls(particles):
    ''' botsing met wanden controleren voor alle deeltjes in volume '''
    for p in particles:
        box_collision(p)
```

#### Integreren in tijdstap

Nu moeten we alle functies op de juiste manier combineren om de simulatie een tijdstap te laten maken:

```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
def take_time_step(particles):
    for p in particles:
        p.update_position()
        
    handle_collisions(particles)
    handle_walls(particles)  

```

### Uitvoeren simulatie en tonen resultaat

Zoals aangegeven, kunnen we een animatie maken van de positie en snelheid als functie van de tijd, maar we kunnen ook het eindresultaat tonen en interpreteren:

```python
particles = []
create_particles(particles)
for i in range(100):
    take_time_step(particles)

plt.figure()
plt.xlabel('x')
plt.ylabel('y')
plt.gca().set_aspect('equal')
plt.xlim(-BOX_SIZE_0/2, BOX_SIZE_0/2)
plt.ylim(-BOX_SIZE_0/2, BOX_SIZE_0/2)

for p in particles:
    plt.plot(p.r[0], p.r[1], 'k.', ms=25)
    plt.arrow(p.r[0], p.r[1], p.v[0], p.v[1], 
              head_width=0.05, head_length=0.1, color='red')
plt.show()
```

### Toevoegen animatie

Zoals gezegd: het kost veel meer rekenkracht om een animatie te maken over de tijd. Soms kan het wel helpen om te zien of de simulatie aan alle verwachtingen voldoet. 

```python
from matplotlib.animation import FuncAnimation
from IPython.display import HTML

fig, ax = plt.subplots()
ax.set_xlabel('x')
ax.set_ylabel('y')
ax.set_xlim(-BOX_SIZE_0/2, BOX_SIZE_0/2)
ax.set_ylim(-BOX_SIZE_0/2, BOX_SIZE_0/2)
ax.set_aspect('equal')
dot, = ax.plot([], [], 'ro', ms=13);

def init():
    dot.set_data([], [])
    return dot,

def update(frame):
    take_time_step(particles)
    dot.set_data([p.r[0] for p in particles], [p.r[1] for p in particles])
    return dot,

ani = FuncAnimation(fig, update, frames=100, init_func=init, blit=True, interval=50)
HTML(ani.to_jshtml())
```

### Controle code

Om te controleren of onze code werkt passen we nu de code aan.

```{exercise}
:label: ex-recap-7
Voeg aan de simulatie een regel toe die voor elke tijdstap bepaalt wat de totale kinetische energie is voor alle deeltjes en neem deze waarde op in een array die bij elke tijdstap met één element groeit in lengte. Maak vervolgens een plot van de totale kinetische energie als functie van de tijd gedurende een simulatie van 100 tijdstappen.
```

```python tags=["NB2_ex7"]
# plotten van kinetische energie als functie van tijd

particles = []
energy_tot = []
create_particles(particles)
for i in range(100):
    take_time_step(particles)
    # voeg de som van de kinetische energie in deze stap toe aan energy_tot 
    energy_tot.append(sum(p.kin_energy for p in particles))

# plot de figuur van de kinetische energie als functie van de tijd. 
tijd = np.arange(1, len(energy_tot) + 1) * DT
plt.figure()
plt.plot(tijd, energy_tot, 'b.-')
plt.xlabel('tijd (tijdseenheden)')
plt.ylabel('totale kinetische energie (energie-eenheden)')
plt.title('Totale kinetische energie per tijdstap')
plt.show()

print("Variatie in de energie:", max(energy_tot) - min(energy_tot))
```

```{exercise} 
:label: ex-recap-8
Als je heel nauwkeurig naar de waarde voor de totale kinetische energie kijkt, dan varieert deze toch. Zoom hiervoor goed in op de as voor de energie. Op welke energieschaal gebeurt dit en is de oorzaak?
```

```{solution} ex-recap-8
De totale energie ($N\cdot\tfrac12 m V_0^2 = 20$) varieert pas op een schaal van ongeveer $10^{-14}$, dus relatief zo'n $10^{-15}$–$10^{-16}$. Natuurkundig blijft de energie behouden: de botsingsformules zijn exact elastisch en de periodieke randen veranderen de snelheid niet. De variatie komt door **afrondingsfouten**: een computer rekent met floating-point getallen van ongeveer 16 significante cijfers, en bij elke botsing wordt er een klein beetje afgerond.
```


Voor simulaties waarbij de kans op botsingen heel groot is (richting vloeistof), is er een handige methode om de snelheid van je simulatie op te voeren.
In onderstaande code wordt daar een voorbeeld van gegeven.

```{code} python
def handle_collisions(particles):
    ignore_list = []
    for i, p1 in enumerate(particles):
        if p1 in ignore_list:
            continue
        for j, p2 in enumerate(particles):
            if p1 is p2:
                continue                
            if collide_detection(particles[i], particles[j]):
                particle_collision(particles[i], particles[j])
                ignore_list.append(p2)
```

```{exercise} Controleren van beperkingen 🌶 
:label: ex-recap-10

Leg uit wat deze code precies doet. 

Maak een script waarbij twee deeltjes met dezelfde (absolute) snelheid op een derde deeltje afbewegen en tegelijk zouden botsen.
- Laat zien dat 'slechts' twee deeltjes een interactie met elkaar aan gaan.
- Leg uit waarom dat een acceptabele benadering is wanneer je veel deeltjes botsingen per tijdseenheid hebt.
- Voor wie een uitdaging wil: maak een grafiek met het aantal botsingen per tijdseenheid. Dit om bovenstaande benadering verder te verantwoorden.
```

**Wat de code doet:** voor elk deeltje `p1` wordt gekeken met welk ander deeltje `p2` het overlapt. Botsen ze, dan wordt de botsing uitgevoerd en komt `p2` op de `ignore_list`. Een deeltje op die lijst wordt daarna overgeslagen als `p1`: het hoeft niet nog eens alle andere deeltjes af te zoeken. Dat scheelt rekentijd als er veel botsingen zijn. Botsingen worden altijd **per paar** afgehandeld: er bestaat geen formule voor drie deeltjes tegelijk.

```python
# Drie deeltjes: A en B bewegen met dezelfde snelheid naar C toe en raken C tegelijk
def handle_collisions_ignore(particles):
    ignore_list = []
    paren = []
    for i, p1 in enumerate(particles):
        if p1 in ignore_list:
            continue
        for j, p2 in enumerate(particles):
            if p1 is p2:
                continue
            if collide_detection(particles[i], particles[j]):
                v_voor = p2.v.copy()
                particle_collision(particles[i], particles[j])
                if not np.allclose(v_voor, p2.v):
                    paren.append((i, j))      # dit paar heeft echt gebotst
                ignore_list.append(p2)
    return paren

A = ParticleClass(m=1.0, v=[ 1.0, 0], r=[-0.55, 0], R=RADIUS)
C = ParticleClass(m=1.0, v=[ 0.0, 0], r=[ 0.0,  0], R=RADIUS)
B = ParticleClass(m=1.0, v=[-1.0, 0], r=[ 0.55, 0], R=RADIUS)
drie = [A, C, B]

p_voor = sum(p.momentum for p in drie); E_voor = sum(p.kin_energy for p in drie)
paren = handle_collisions_ignore(drie)
p_na = sum(p.momentum for p in drie); E_na = sum(p.kin_energy for p in drie)

namen = ['A', 'C', 'B']
print("Botsende paren:", [(namen[i], namen[j]) for i, j in paren])
print("Snelheden na:  A =", A.v, " C =", C.v, " B =", B.v)
print("Impuls voor/na:", p_voor, p_na, "  Energie voor/na:", E_voor, E_na)
```

**Resultaat en uitleg:** er botsen steeds maar **twee deeltjes tegelijk**: eerst A met C, daarna C met B. A blijft stilstaan, C gaat naar links en B naar rechts. Een echte gelijktijdige botsing zou symmetrisch zijn (A en B allebei terug), maar impuls en energie blijven wel behouden.
Dat is een acceptabele benadering: dat drie deeltjes elkaar *precies* in dezelfde tijdstap raken is bij een kleine tijdstap heel zeldzaam. Met veel botsingen per tijdseenheid middelen zulke kleine afwijkingen uit, en voor grootheden als druk en temperatuur tellen alleen behoud van impuls en energie, en die klopt.


````{tip} Nog sneller
Er is een manier om je script nog sneller te maken. 
Die methode gaat wel voorbij aan wat we verwachten van eerstejaars, maar het idee is de moeite waard om te bekijken.
Bij $N$ deeltjes zou je $\frac{N(N-1)}{2}$ mogelijke botsingen moeten bekijken. 
Door gebruik te maken van een ignore list maak je die mogelijk aantal botsingen al een stuk minder.
Maar je zou ook er van uit kunnen gaan dat botsingen slechts plaats vinden met deeltjes die in de buurt zijn.
Als je een grid maakt en elk deeltje in een grid zet, hoeft elk deeltje slechts in de naastgelegen velden te "kijken" of daar een deeltje aanwezig is waarmee een botsing kan plaats vinden.

In onderstaande figuur is dat weergegeven. 
Het lichtrode deeltje heeft potentieel maar negen mogelijke botsingen. 
Dat script kan verder geoptimaliseerd worden door van links naar rechts per grid te lopen, dan hoeven zelfs niet alle velden bekeken te worden.

```{figure} ../figures/grid.png
:width: 50%
```

````


In de volgende notebooks maken we veelal gebruik van numpy functies.
In sommige gevallen is dat sneller, maar lang niet altijd.
Het is good-practice om na te gaan wat sneller is.
Aan de andere kant moet de tekst ook leesbaar blijven...

Als onderdeel om excellent te scoren verwachten we dat je een aantal checks tussendoor doet om code sneller te maken.
In onderstaande testcode, gemaakt door Josh Sleijfer wordt een van die functies getest.
Wat blijkt?
Voor "kleine" vectoren is het sneller om geen gebruik te maken van Numpy maar voor grotere vectoren wel!

```{code} python
import numpy as np
import time

L = 2                # lengte van de vector
repeats = 1_000_000  # aantal herhalingen

rnd_vec1 = np.random.rand(L, repeats)
 
# test numpy dot product
t0 = time.perf_counter()
for vec1 in rnd_vec1.T:
    dot = np.dot(vec1, vec1)
t1 = time.perf_counter()

print(f"Numpy: Time taken for {repeats} dot products of length {L}: {t1 - t0:.4f} seconds")

# test no numpy dot product 
t0 = time.perf_counter()
for vec1 in rnd_vec1.T:
    dot = vec1[0] * vec1[0] + vec1[1] * vec1[1] # + vec1[2] * vec1[2] + vec1[3] * vec1[3] # don't forget to adjust!
t1 = time.perf_counter()

print(f"No Numpy: Time taken for {repeats} dot products of length {L}: {t1 - t0:.4f} seconds")

# test fully vectorized 
t0 = time.perf_counter()
dot = np.sum(rnd_vec1[0] * rnd_vec1[0] + rnd_vec1[1] * rnd_vec1[1])
t1 = time.perf_counter()
print(f"Fully vectorized: Time taken for {repeats} dot products of length {L}: {t1 - t0:.4f} seconds")

```



## Brownian motion

Een van de bekendste voorbeelden van botsende deeltjes in de natuur is Brownian motion.
Fijn gemalen pollen in water lijken te dansen in willekeurige richting.
Dit komt doordat de pollen worden geraakt door watermoleculen die in alle richtingen bewegen.
Omdat de pollen veel zwaarder zijn dan watermoleculen, dus de beweging van de pollen is veel langzamer en minder "intens" dan die van de watermoleculen.
Dit proces van willekeurige beweging door botsingen met kleinere deeltjes wordt Brownian motion genoemd en kunnen we simuleren op basis van ons (premature) botsingsmodel.
Daarbij kunnen we ook gebruik maken van de zojuist geleerde manier van tracking van deeltjes, waarbij we een zowel het zware bolletjes als een enkel deeltje kunnen volgen.

Let op!
We bestuderen hier nog geen thermische effecten, deze opdrachten zijn met name bedoeld om beter te begrijpen hoe het botsingsmodel in elkaar zit.

Voor een theoretische achtergrond over Brownian motion, verwijzen we naar de [Feynman lectures on Physics](https://www.feynmanlectures.caltech.edu/I_41.html).

```{warning}
In dit notebook zitten delen waar ruimte is om code toe te voegen, maar waarbij je denkt... waarom dan?
In een latere opdracht moet je terug naar die cell en de juiste code toevoegen.
```

```python
import numpy as np
import matplotlib.pyplot as plt
```

```python tags=["NB2_init"]
# Maken van de ParticleClass

class ParticleClass:
    # Het maken van het deeltje
    def __init__(self, m, v, r, R, c):
        self.m = m                         
        self.v = np.array(v, dtype=float)  
        self.r = np.array(r, dtype=float)  
        self.R = R  
        self.c = c

    # Het updaten van de positie, eventueel met zwaartekracht
    def update_position(self):
        self.r += self.v * dt #+ 1/2 * a * dt**2  
              
    # Harde wand
    def boxcollision(self):
        if abs(self.r[0]) + self.R > Box_length: 
            self.v[0] = -self.v[0]                                  # Omdraaien van de snelheid
            self.r[0] = np.sign(self.r[0]) * (Box_length - self.R)  # Zet terug net binnen box                 
        if abs(self.r[1]) + self.R > Box_length: 
            self.v[1] = -self.v[1]     
            self.r[1] = np.sign(self.r[1]) * (Box_length - self.R) 
            
    @property
    def momentum(self):
        return self.m * self.v
    
    @property
    def kin_energy(self):
        return 1/2 * self.m * np.dot(self.v, self.v)
```

```python tags=["NB2_init"]
# Aanmaken van de randvoorwaarden en initiele condities
Box_size_0 = 10
Box_length_0 = Box_size_0/2
Box_length = Box_length_0     # De grootte van de box kan wijzigen!

# Particles
dt = 0.1
particles = []
N = 40
v_0 = 1

dt = 0.04

# Aanmaken van deeltjes
for i in range(N-1):
    vx = np.random.uniform(-v_0,v_0)
    vy = np.random.choice([-1, 1])*np.sqrt(v_0**2-vx**2)        
    pos = Box_length_0*np.random.uniform(-1,1,2)
    particles.append(ParticleClass(m=1.0, v=[vx, vy], r = pos, R=.5,c='blue')) 

# Brownse deeltje: één zwaar deeltje (20x zo zwaar), in rust, midden in de box, rood gekleurd.
# Het is het laatste deeltje in de lijst: particles[N-1]
particles.append(ParticleClass(m=20.0, v=[0, 0], r = [0, 0], R=.5,c='red')) 

```

```{exercise} Brownian motion
:label: ex-brownian-1

Leg uit wat er in de laatste regel van bovenstaande script gebeurt.
Voeg voor deze regel goede metadata toe.
```

```{solution} ex-brownian-1
In de lus worden $N-1 = 39$ lichte (blauwe) deeltjes gemaakt. De laatste regel voegt daar één extra deeltje aan toe: een **zwaar deeltje** met massa 20 (20 keer zo zwaar als de andere), zonder snelheid, precies in het midden $(0, 0)$ en rood gekleurd. Dit is ons "stuifmeelkorreltje": het zware Brownse deeltje dat door de lichte deeltjes wordt aangestoten. Omdat het als laatste wordt toegevoegd, is het `particles[N-1]`. Als metadata staat er commentaar boven de regel dat uitlegt wat het deeltje is.
```


Er is een doos vol met deeltjes op willekeurige positie aangemaakt.
We willen kijken waar de deeltjes zijn terechtgekomen.
Hieronder staat dit weergegeven. 



```python
# Inspecteren van beginsituatie
plt.figure()

plt.xlabel('x')
plt.ylabel('y')

plt.xlim(-Box_length_0,Box_length_0)
plt.ylim(-Box_length_0,Box_length_0)


for particle, particle_object in enumerate(particles):
    plt.plot(particle_object.r[0],particle_object.r[1],color=particle_object.c,marker='.')
    plt.arrow(particle_object.r[0],particle_object.r[1], 
              particle_object.v[0],particle_object.v[1], 
              head_width=0.05, head_length=0.1, color='red')
plt.show()

```

```{exercise} 
:label: ex-brownian-2

Er staat ook code met comments ervoor, wat doet deze code? 
Check je antwoord door de comments weg te halen.
Hoe wordt er voor gezorgd dat de snelheid van elk deeltje gelijk is?
```

```{solution} ex-brownian-2
De code in commentaar tekent bij elk deeltje een rode **pijl voor de snelheid**: hij begint bij de positie en wijst in de richting van $\vec v$, met een lengte gelijk aan de snelheid. Na het weghalen van de `#` zie je dat alle blauwe pijlen even lang zijn en het zware deeltje geen pijl heeft (het staat stil).
Dat elk licht deeltje dezelfde snelheid heeft komt door $v_y = \pm\sqrt{v_0^2 - v_x^2}$: dan is $|\vec v| = \sqrt{v_x^2+v_y^2} = v_0$ voor ieder deeltje.
```

We gaan nu de functies van de simulatie weer aanroepen:

```python
# Het bepalen of er een botsing plaats vindt
def collide_detection(self, other):
    dx = self.r[0] - other.r[0]
    dy = self.r[1] - other.r[1]
    rr = self.R + other.R
    return  dx**2+dy**2 < rr**2 
        
def particle_collision(p1: ParticleClass, p2: ParticleClass):
    """ past snelheden aan uitgaande van overlap """
    m1, m2 = p1.m, p2.m
    delta_r = p1.r - p2.r
    delta_v = p1.v - p2.v
    dot_product = np.dot(delta_r, delta_v)
    
    # Als deeltjes van elkaar weg bewegen dan geen botsing
    if dot_product >= 0: # '='-teken voorkomt ook problemen als delta_r == \vec{0}
        return False
    
    distance_squared = np.dot(delta_r, delta_r) 
    # Botsing oplossen volgens elastische botsing in 2D
    p1.v -= 2 * m2 / (m1 + m2) * dot_product / distance_squared * delta_r
    p2.v += 2 * m1 / (m1 + m2) * dot_product / distance_squared * delta_r
    return True                      # er heeft echt een botsing plaatsgevonden

counter = 0                          # telt het aantal botsingen (wordt elke tijdstap op 0 gezet)

def handle_collisions(particles):
    global counter                   # zodat we de counter buiten de functie kunnen ophogen
    """ alle onderlinge botsingen afhandelen voor deeltjes in lijst """
    num_particles = len(particles)
    for i in range(num_particles):
        for j in range(i+1, num_particles):
            if collide_detection(particles[i], particles[j]):
                if particle_collision(particles[i], particles[j]):
                    counter += 1     # alleen echte botsingen tellen

```

In onderstaande code geven we de code voor de simulatie en volgen we de positie van het zware deeltje. 

```python
# tracken van het zware deeltje
track_x = []
track_y = []

# tracken van een licht deeltje (het eerste deeltje in de lijst)
track_x2 = []
track_y2 = []

botsingen = []                       # aantal botsingen per tijdstap

for i in range(400):
    counter = 0                      # counter voor deze tijdstap op 0
    
    for p in particles:        
        p.update_position()    # Update positie        
        p.boxcollision()         # Wandbotsing werkt per deeltje
        
    handle_collisions(particles)

    botsingen.append(counter)        # aantal botsingen in deze tijdstap opslaan
    
    track_x.append(particles[N-1].r[0])
    track_y.append(particles[N-1].r[1])
    track_x2.append(particles[0].r[0])
    track_y2.append(particles[0].r[1])
    
tijd = np.arange(len(botsingen)) * dt

plt.figure()
plt.plot(track_x,track_y,'r', label='zwaar deeltje (m = 20)')
plt.plot(track_x2,track_y2,'b', lw=0.8, alpha=0.7, label='licht deeltje (m = 1)')
plt.plot(track_x[0], track_y[0], 'ro', ms=4)
plt.plot(track_x2[0], track_y2[0], 'bo', ms=4)
plt.xlim(-Box_length_0, Box_length_0)
plt.ylim(-Box_length_0, Box_length_0)
plt.gca().set_aspect('equal')
plt.xlabel('x')
plt.ylabel('y')
plt.title('Pad van een zwaar en een licht deeltje')
plt.legend(loc='upper right', fontsize=8)
plt.show()
```

```python editable=true slideshow={"slide_type": ""} tags=["remove-input", "remove-output"]
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from IPython.display import HTML
from matplotlib.animation import FFMpegWriter


# ---- tracking arrays ----
track_x, track_y = [], []          # zwaar deeltje (bijv. particles[N-1])
track_x2, track_y2 = [], []        # tweede deeltje (bijv. particles[0])
botsingen = []

# ---- figure setup ----
fig, ax = plt.subplots()
ax.set_xlabel('x')
ax.set_ylabel('y')
ax.set_xlim(-Box_size_0/2, Box_size_0/2)
ax.set_ylim(-Box_size_0/2, Box_size_0/2)
ax.set_aspect('equal')

# alle deeltjes als rode punten
dots, = ax.plot([], [], 'ro', ms=18)

# de twee deeltjes extra benadrukken
heavy_dot, = ax.plot([], [], 'ko', ms=20)   # zwaar
light_dot, = ax.plot([], [], 'bo', ms=18)   # tweede (blauw)

# ---- NIEUW: lijnen voor de paden ----
heavy_path, = ax.plot([], [], 'k-', lw=1, alpha=0.8)
light_path, = ax.plot([], [], 'b-', lw=1, alpha=0.8)

def init():
    dots.set_data([], [])
    heavy_dot.set_data([], [])
    light_dot.set_data([], [])
    heavy_path.set_data([], [])
    light_path.set_data([], [])
    return dots, heavy_dot, light_dot, heavy_path, light_path

def update(frame):
    global counter                  # zelfde counter als in handle_collisions
    counter = 0

    for p in particles:
        p.update_position()
        p.boxcollision()

    handle_collisions(particles)

    botsingen.append(counter)

    # ---- track punten ----
    track_x.append(particles[N-1].r[0])
    track_y.append(particles[N-1].r[1])

    track_x2.append(particles[0].r[0])
    track_y2.append(particles[0].r[1])

    # ---- update alle deeltjes ----
    xs = [p.r[0] for p in particles]
    ys = [p.r[1] for p in particles]
    dots.set_data(xs, ys)

    # ---- update de 2 highlights ----
    heavy_dot.set_data([track_x[-1]], [track_y[-1]])
    light_dot.set_data([track_x2[-1]], [track_y2[-1]])

    # ---- NIEUW: update de paden ----
    heavy_path.set_data(track_x, track_y)
    light_path.set_data(track_x2, track_y2)

    return dots, heavy_dot, light_dot, heavy_path, light_path

ani = FuncAnimation(fig, update, frames=400, init_func=init, blit=True, interval=50)
HTML(ani.to_jshtml())


# writer = FFMpegWriter(
#     fps=30,
#     metadata=dict(artist='Jij'),
#     bitrate=5000
# )

# ani.save("deeltjes_hd.mp4", writer=writer, dpi=200)
ani.save("deeltjes.gif", writer="pillow", fps=20)
```

```{exercise} Brownian motion in beeld
:label: ex-brownian-3
- Draai de simulatie een keer en bestudeer de output.
- Voeg zelf een tweede tracking toe van een licht deeltje en verbeter de plot.
- Wat zijn overeenkomsten en verschillen tussen de beweging van de twee deeltjes?
- Wat valt je op als je de simulatie een aantal keer runt?
```

```{solution} ex-brownian-3
**Overeenkomsten:** beide deeltjes bewegen in rechte stukjes die bij elke botsing van richting veranderen; beide paden zijn willekeurig (een *random walk*) en blijven binnen de harde wanden.

**Verschillen:** het lichte deeltje beweegt snel (≈ $v_0$) en legt lange, rechte stukken af die bij een botsing sterk van richting veranderen; het vult na een tijdje de hele box. Het zware deeltje beweegt veel langzamer: één botsing met een licht deeltje geeft het maar een klein duwtje (de impuls wordt verdeeld over een 20 keer grotere massa). Het maakt kleine, schokkerige stapjes en blijft in de buurt van het midden: dat is Brownse beweging.

**Meerdere keren runnen:** het pad is elke keer anders, omdat de beginposities en -richtingen van de lichte deeltjes random zijn. Het gedrag is wel steeds hetzelfde: het zware deeltje schuift langzaam en grillig, het lichte deeltje schiet snel door de box. Alleen statistisch (gemiddeld over veel runs of veel deeltjes) kun je er iets zinnigs over zeggen.
```


We zouden gevoel willen krijgen voor het aantal botsingen dat per tijdseenheid plaatsvindt. 
Elke keer dat er een botsing plaatsvindt, zou de counter met 1 omhoog moeten gaan.
Idealiter wordt het aantal botsingen opgeslagen in een array zodat je het aantal botsingen als functie van de tijd kunt weergeven.

```{exercise}
Pas bovenstaand idee toe in de eerder gemaakte code.
Plot hieronder het aantal botsingen als functie van de tijd.
```

De counter zit in `handle_collisions` (die telt alleen echte botsingen) en wordt in de tracking-cel per tijdstap opgeslagen in `botsingen`.

```python
# aantal botsingen als functie van de tijd (uit de tracking-simulatie hierboven)
botsingen_arr = np.array(botsingen)

plt.figure()
plt.plot(tijd, botsingen_arr, 'k.', ms=3, label='per tijdstap')
# lopend gemiddelde over 25 tijdstappen, zodat de trend zichtbaar wordt
venster = 25
lopend = np.convolve(botsingen_arr, np.ones(venster)/venster, mode='valid')
plt.plot(tijd[venster-1:], lopend, 'r-', label=f'gemiddelde over {venster} stappen')
plt.xlabel('tijd (tijdseenheden)')
plt.ylabel('aantal botsingen per tijdstap')
plt.title('Aantal botsingen als functie van de tijd')
plt.legend()
plt.show()

print("Totaal aantal botsingen:", botsingen_arr.sum())
print("Gemiddeld aantal botsingen per tijdseenheid:", botsingen_arr.sum() / (len(botsingen_arr) * dt))
```

```{warning} 🌶 Let op!
:icon: false
De onderstaande opdrachten vallen buiten de stof maar tellen mee als je excellent wilt behalen.
```

In zulke fysica modellen is de afgelegde weg (afstand tussen begin en eindpunt) van belang.
Deze afgelegde weg zegt iets over de snelheid van difussie.
Idealiter bekijken we een histogram.
Maar voor een histogram hebben we veel deeltjes nodig.



```{exercise} Afgelegde weg 🌶
:label: ex-brownian-4

- Maak een simulatie met 361 deeltjes, waarvan 1 zwaar deeltje.
- Houd rekening met de boxgrootte, deze moet mee schalen!
- Maak een histogram van de afgelegde weg voor alle deeltjes. 
- Geef de afgelegde weg van het grote deeltje duidelijk aan.
```


```python tags=["NB2_brownian_distance_histogram"] editable=true slideshow={"slide_type": ""}
# 361 deeltjes, waarvan 1 zwaar. Om dit binnen redelijke tijd te laten draaien
# rekenen we met numpy-arrays (alle deeltjes tegelijk) in plaats van met losse objecten.
N_hist = 361                                  # 19 x 19 deeltjes
oppervlak_per_deeltje = 10**2 / 40            # zelfde dichtheid als bij 40 deeltjes in een box van 10 x 10
Box_size_hist = np.sqrt(N_hist * oppervlak_per_deeltje)   # box schaalt mee: ~30
Box_length_hist = Box_size_hist / 2
R_hist = 0.5
v0_hist = 1.0
dt_hist = 0.04
stappen_hist = 400

# beginposities op een rooster (geen overlap), met het zware deeltje precies in het midden
rooster = np.linspace(-Box_length_hist + 1, Box_length_hist - 1, 19)
X, Y = np.meshgrid(rooster, rooster)
pos = np.column_stack([X.ravel(), Y.ravel()])
i_zwaar = N_hist // 2                          # middelste roosterpunt = (0, 0)

hoek = np.random.uniform(0, 2*np.pi, N_hist)   # random richting, snelheid v0
vel = v0_hist * np.column_stack([np.cos(hoek), np.sin(hoek)])
massa = np.ones(N_hist)
massa[i_zwaar] = 20.0
vel[i_zwaar] = 0.0

startpos = pos.copy()

for stap in range(stappen_hist):
    pos += vel * dt_hist

    # harde wanden
    for k in range(2):
        buiten = np.abs(pos[:, k]) + R_hist > Box_length_hist
        vel[buiten, k] *= -1
        pos[buiten, k] = np.sign(pos[buiten, k]) * (Box_length_hist - R_hist)

    # botsingen: alle paren in één keer controleren
    dr = pos[:, None, :] - pos[None, :, :]
    afstand2 = np.sum(dr**2, axis=2)
    ii, jj = np.where(np.triu(afstand2 < (2*R_hist)**2, k=1))
    for i, j in zip(ii, jj):
        d_r = pos[i] - pos[j]
        d_v = vel[i] - vel[j]
        dot = np.dot(d_r, d_v)
        if dot >= 0:                       # bewegen al uit elkaar
            continue
        m1, m2 = massa[i], massa[j]
        factor_b = dot / np.dot(d_r, d_r)
        vel[i] -= 2 * m2 / (m1 + m2) * factor_b * d_r
        vel[j] += 2 * m1 / (m1 + m2) * factor_b * d_r

# afgelegde weg = afstand tussen begin- en eindpunt, voor elk deeltje
afgelegde_weg = np.linalg.norm(pos - startpos, axis=1)     # array met 361 waarden

plt.figure()
plt.hist(np.delete(afgelegde_weg, i_zwaar), bins=30, color='tab:blue', alpha=0.7, label='lichte deeltjes (m = 1)')
plt.axvline(afgelegde_weg[i_zwaar], color='red', lw=2, label=f'zwaar deeltje (m = 20): {afgelegde_weg[i_zwaar]:.2f}')
plt.xlabel('afgelegde weg (afstand begin-eind)')
plt.ylabel('aantal deeltjes')
plt.title(f'Afgelegde weg na {stappen_hist} stappen ({N_hist} deeltjes, box {Box_size_hist:.0f} x {Box_size_hist:.0f})')
plt.legend()
plt.show()
```

**Wat je ziet:** de lichte deeltjes hebben een brede verdeling van afgelegde wegen (ze zijn snel en worden alle kanten op gestuurd). Het zware deeltje komt bijna niet van zijn plek: het ligt helemaal links in het histogram. Zware deeltjes diffunderen veel langzamer.


En nu we toch bezig zijn met twee verschillende deeltjes.... 

We kunnen twee "groepen" van deeltjes aanmaken, elk  met een andere massa. Als we dan de zwaartekracht aan zetten, dan zouden we verwachten dat de lichtere deeltjes boven komen "drijven".

```{exercise} Onderzoek dit vermoeden 🌶
- maak daartoe de box 2x zo hoog als breed
- verdubbel het totaal aantal deeltjes
- zet een artificieel grote zwaartekracht aan
```

```python
# Twee groepen deeltjes in een zwaartekrachtsveld: komen de lichte deeltjes boven drijven?
N_g = 80                                   # 2 x zoveel deeltjes
breedte, hoogte = 10.0, 20.0               # box 2 x zo hoog als breed
R_g = 0.3
dt_g = 0.02
stappen_g = 4000
g = np.array([0.0, -0.1])                  # artificieel grote zwaartekracht (in simulatie-eenheden)

massa_g = np.r_[np.ones(N_g//2), 5*np.ones(N_g//2)]     # helft licht (m=1), helft zwaar (m=5)
licht = massa_g == 1

# willekeurige beginposities zonder overlap
pos_g = []
while len(pos_g) < N_g:
    kandidaat = np.random.uniform([-breedte/2 + R_g, -hoogte/2 + R_g], [breedte/2 - R_g, hoogte/2 - R_g])
    if all(np.sum((kandidaat - q)**2) > (2*R_g)**2 for q in pos_g):
        pos_g.append(kandidaat)
pos_g = np.array(pos_g)
hoek_g = np.random.uniform(0, 2*np.pi, N_g)
vel_g = np.column_stack([np.cos(hoek_g), np.sin(hoek_g)])  # snelheid 1 voor alle deeltjes

gem_h_licht, gem_h_zwaar = [], []
for stap in range(stappen_g):
    vel_g += g * dt_g
    pos_g += vel_g * dt_g

    # harde wanden (box is niet vierkant)
    for k, L in enumerate([breedte/2, hoogte/2]):
        buiten = np.abs(pos_g[:, k]) + R_g > L
        vel_g[buiten, k] = -np.sign(pos_g[buiten, k]) * np.abs(vel_g[buiten, k])
        pos_g[buiten, k] = np.sign(pos_g[buiten, k]) * (L - R_g)

    # onderlinge botsingen
    dr = pos_g[:, None, :] - pos_g[None, :, :]
    ii, jj = np.where(np.triu(np.sum(dr**2, axis=2) < (2*R_g)**2, k=1))
    for i, j in zip(ii, jj):
        d_r = pos_g[i] - pos_g[j]; d_v = vel_g[i] - vel_g[j]
        dot = np.dot(d_r, d_v)
        if dot >= 0:
            continue
        m1, m2 = massa_g[i], massa_g[j]
        fb = dot / np.dot(d_r, d_r)
        vel_g[i] -= 2*m2/(m1+m2) * fb * d_r
        vel_g[j] += 2*m1/(m1+m2) * fb * d_r

    gem_h_licht.append(pos_g[licht, 1].mean())
    gem_h_zwaar.append(pos_g[~licht, 1].mean())

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 5))
ax1.plot(pos_g[licht, 0], pos_g[licht, 1], 'o', color='tab:blue', ms=5, label='licht (m = 1)')
ax1.plot(pos_g[~licht, 0], pos_g[~licht, 1], 'o', color='tab:red', ms=5, label='zwaar (m = 5)')
ax1.set_xlim(-breedte/2, breedte/2); ax1.set_ylim(-hoogte/2, hoogte/2); ax1.set_aspect('equal')
ax1.set_xlabel('x'); ax1.set_ylabel('y'); ax1.set_title('Eindsituatie'); ax1.legend(fontsize=8)

t_g = np.arange(stappen_g) * dt_g
ax2.plot(t_g, gem_h_licht, color='tab:blue', label='licht (m = 1)')
ax2.plot(t_g, gem_h_zwaar, color='tab:red', label='zwaar (m = 5)')
ax2.set_xlabel('tijd'); ax2.set_ylabel('gemiddelde hoogte y'); ax2.set_title('Gemiddelde hoogte per groep'); ax2.legend()
plt.tight_layout()
plt.show()

print("Gemiddelde hoogte laatste kwart, licht:", np.mean(gem_h_licht[-stappen_g//4:]))
print("Gemiddelde hoogte laatste kwart, zwaar:", np.mean(gem_h_zwaar[-stappen_g//4:]))
```

**Conclusie:** het vermoeden klopt. Door botsingen delen de deeltjes hun energie: gemiddeld krijgen ze dezelfde kinetische energie ($\approx k_BT$). Een zwaar deeltje heeft voor dezelfde hoogte meer zwaarte-energie ($mgh$) nodig, dus de zware deeltjes zakken naar de bodem en de lichte deeltjes hebben gemiddeld een grotere hoogte: ze "drijven" boven. Dit is hetzelfde principe als de barometrische hoogteformule, waarin de dichtheid afneemt als $e^{-mgh/k_BT}$.
