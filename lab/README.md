# Lokalne eksperymenty z CM 0.4.4 na Macu

[Wyniki 0.4.4-omc2 i dobór profilu](OMC2.md) · [Pomiar jednego kroku MPI](STEP.md) · [Równoległa praca obu faz](OVERLAP.md) · [FLINT i GMP](arith/README.md) · [Metal](metal/README.md)

Skrypty domyślnie budują i uruchamiają wersję w `.cm-lab/omc2`. Aby wznowić starszą próbę z `.cm-lab/candidate`, wybierz `CM_BENCH_BUILD=candidate` i zachowaj tamten plik wykonywalny. Skrypt wznowienia wymaga zgodności jego SHA-256 z zapisem próby.

[Pierwsza seria](RESULTS.md) · [Pomiary CSV](results.csv) · [Duże liczby na ośmiu procesach](LARGE-MPI.md) · [Weryfikacja, dyskryminanty i długie próby](CPU.md) · [Łatka do czystego CM](cm-0.4.4-local.patch)

Katalog główny zawiera zmienione źródła. Skrypt przygotowujący tworzy lokalną kopię wydania w `.cm-lab/upstream`. W tym repozytorium zmiany są już zastosowane. Historyczna łatka z pierwszej serii obejmuje kod i testy w `lib/` i `tests/`. Można ją nałożyć jeden raz w osobnym katalogu z oryginalnym CM 0.4.4. Skrypty i dane z `lab/` są osobne. Wszystkie polecenia poniżej zakładają katalog główny projektu. Dane wejściowe są lokalne i zdefiniowane w `lab/bench.py`.

## Uruchomienie na tym Macu

Po sklonowaniu wykonaj najpierw kroki z sekcji [Budowa i testy](#budowa-i-testy). Po przygotowaniu obu wersji nowy pomiar można wykonać tak

```sh
python3 -B lab/bench.py porownanie-01 --cases m2203 m3217 --profiles reference fast24 fast25 --repeat 2
python3 -B lab/report.py porownanie-01 > .cm-lab/logs/porownanie-01.csv
```

Każde uruchomienie wymaga nowej etykiety, żeby uniknąć przypadkowego wznowienia starego dowodu. Skrypt wykonuje próby kolejno i odwraca kolejność profili co drugie powtórzenie. Wyniki, logi, dane wejściowe, sumy SHA-256 i certyfikaty trafiają do `.cm-lab/runs/<etykieta>/<liczba>-<profil>-<powtórzenie>/`.

Lokalny test obu kolejek MPI zajmuje osiem procesów, w tym koordynatora. Skrypt wskazuje wyłącznie localhost i komunikację danych przez pamięć współdzieloną. Open MPI wymaga możliwości otwarcia lokalnych gniazd. Przy ośmiu procesach nie uruchamiaj równolegle kolejnego testu ani kompilacji, aby zachować łączny limit.

```sh
python3 -B lab/bench.py kolejki-01 --ranks 8 --cases p1001 --profiles fixed24 dynamic24
```

Do porównania z oryginalnym CM na dużych liczbach użyj tego samego limitu ośmiu procesów dla obu wersji. Skrypt `paired.py` wymaga pełnej serii pomiarów. Dla każdej liczby oblicza iloraz median, stosunek najlepszego czasu oryginału do najgorszego czasu zmienionej wersji i osobne przyspieszenie w każdej parze. Opcja `--include-gp` dolicza czas dodatkowej kontroli zapisanego dowodu do każdej próby przed policzeniem statystyk.

```sh
python3 -B lab/bench.py duze-01 --ranks 8 --cases p1501 p2001 --profiles fixed24 reference --repeat 2
python3 -B lab/report.py duze-01 > .cm-lab/logs/duze-01.csv
python3 -B lab/paired.py .cm-lab/logs/duze-01.csv --ranks 8 --cases p1501 p2001 --profile fixed24 --repeat 2
```

Do pomiaru samej drugiej fazy użyj ukończonego pliku pierwszej fazy danej liczby. Skrypt skopiuje go do nowego katalogu i sprawdzi, czy jego zawartość pozostała identyczna.

```sh
python3 -B lab/bench.py punkty-01 --cases m2203 --profiles control scaled --repeat 3 \
    --replay .cm-lab/runs/porownanie-01/m2203-reference-1/proof.cert1
```

Poza zestawem testowym można wywołać bezpośrednio program. Dla każdej nowej liczby użyj nowej ścieżki wyjściowej. Poniższe polecenie wykonuje kontrolę CM. Dodatkową weryfikację w osobnym procesie GP wykonuje skrypt pomiarowy.

```sh
dest=$(mktemp -d "$PWD/.cm-lab/proof.XXXXXXXX") &&
    env CM_ECPP_ADAPTIVE_B=1 CM_ECPP_MAX_B_BITS=24 CM_ECPP_SCALE_POINT=1 \
    .cm-lab/omc2/install/bin/ecpp -v -c -n '10^1000+453' -f "$dest/proof"
```

## Warianty

- `reference` używa oryginalnego algorytmu CM. `control` używa zmienionego programu bez eksperymentalnych przełączników. Obie lokalne kompilacje ograniczają PARI do jednego wątku na proces w kopii `lib/pari.c` używanej tylko do budowania.
- `adaptive` włącza `CM_ECPP_ADAPTIVE_B=1`. Zamiast jednorazowego wyboru granicy usuwania małych czynników na podstawie początkowej liczby, program aktualizuje ją przy przejściach do krótszych liczb w łańcuchu, również po wznowieniu. Dla bieżącej długości L w bitach wyznacza wykładnik `min(limit, 3 * ceil(log2(L)) - 11)`. Zmiana B zmienia również minimalny wymagany spadek liczby bitów.
- `cap24` i `cap25` dodatkowo ograniczają B do odpowiednio 2^24 i 2^25. `CM_ECPP_MAX_B_BITS` przyjmuje liczby 20–31, domyślnie 31. Sam limit bez adaptacji też działa.
- `scaled` włącza `CM_ECPP_SCALE_POINT=1`. Dla niezerowej reszty kwadratowej r = u³ + Au + B nad ciałem pierwszym punkt (ru, r²) leży na izomorficznej krzywej o współczynnikach (Ar², Br³). Pozwala to ominąć pierwiastek modularny. Pozostają mnożenie przez kofaktor, sprawdzenie równania i test rzędu. Przy niepowodzeniu w najwyżej 64 próbach program wraca do pierwotnej metody. `fast24` i `fast25` łączą odpowiedni profil `cap` z `scaled`.
- W MPI poprawka indeksu ostatniej niepełnej partii testów prawdopodobnej pierwszości działa zawsze. Dla 10 kandydatów i 4 pracowników stary kod po partiach 0–3 i 4–7 ponownie wysyłał 4–5 zamiast 8–9. Teraz każdy kandydat ma stały indeks. `CM_ECPP_MPI_DYNAMIC=1` pozwala wysyłać kolejne zadania bez czekania na całą partię. Wynik odpowiada najmniejszemu poprawnemu indeksowi po zebraniu odpowiedzi.
- `fixed24` i `dynamic24` ustawiają `CM_ECPP_MPI_B_BITS=24` i różnią się kolejką. W MPI parametr 20–29 określa szerokość przedziału na pracownika jako potęgę dwójki, domyślnie 29. Efektywne B to ta szerokość razy liczba pracowników w grupie. W lokalnych testach każdy pracownik ma własną grupę. Poza domyślnym wykładnikiem 29 program omija stary dyskowy bufor iloczynów liczb pierwszych. Warianty MPI w tej serii nie stosują adaptacji ani skalowania punktu.

## Budowa i testy

Wymagane są narzędzia wiersza poleceń Apple, Python 3, Homebrew oraz pakiety `gmp mpfr libmpc pari flint open-mpi prrte`. Skrypty używają `/opt/homebrew` lub wartości `BREW_PREFIX`. Przygotowanie pobiera brakujące archiwa MPFRCX 0.6.3 i CM 0.4.4 z serwera projektu i weryfikuje je przez SHA-256. Istniejąca kopia oryginału pozostaje bez zmian. W świeżym klonie skrypt budujący korzysta z plików wygenerowanych przez Autotools dla wersji 0.4.4. Zmiany w konfiguracji budowy wykraczające poza wpisy EXTRA_DIST wymagają ponownego wygenerowania plików przez `autoreconf -fi`. MPFRCX jest instalowany w `.cm-lab/prefix`. Liczbę zadań kompilacji można ograniczyć zmienną `CM_BUILD_JOBS` od 1 do 8.

```sh
lab/prepare-mac.sh
lab/build-mac.sh reference
lab/build-mac.sh omc2
make -C .cm-lab/reference -j8 check
make -C .cm-lab/omc2 -j8 check
python3 -B lab/test-local.py
python3 -B lab/test_omc2_mpi.py
```

Testy dodatkowe sprawdzają kolejność wyników MPI, niepełną partię, konstrukcję punktów dla wyróżników −7, −3 i −4, wznowienie na granicy 1024 bitów, błędne limity B oraz odrzucenie zmienionego certyfikatu lub niezgodnej liczby. Sprawdzają też pliki drugiej fazy zapisane w kolejności kończenia zadań oraz odrzucenie niekompletnych lub pomieszanych par pomiarowych. Osobno sprawdzono na czystej kopii zastosowanie łatki, kompilację, `make check` i obecność nowych plików w `make dist`.

Na komputerze użytym w pierwszej serii Homebrew doinstalował brakujące biblioteki i zależności oraz zaktualizował libevent z 2.1.12_1 do 2.1.13_1. Przy łączeniu pakietu PRRTE wystąpił konflikt strony podręcznika `pterm.1` z PuTTY. Plik PuTTY został zachowany. Skrypty odwołują się bezpośrednio do katalogu `opt/prrte/bin`. Linker ostrzegał o wersji docelowej macOS 26.1 przy bibliotekach dla 27.0. Testy dotyczą macOS 27.2.1 na tym komputerze.

## Weryfikacja wielowątkowa, wybór dyskryminantu i długie pomiary

Profil `fixed24` utrzymuje B = 2^24 w próbach z 8, 12 i 16 procesami Open MPI na tym Macu. Profil `ranked24` stosuje tę samą granicę i dodatkowo ustawia `CM_ECPP_ROOT_PENALTY=24`. W nazwach `ranked12`, `ranked24` i `ranked48` liczba oznacza maksymalną karę w bitach, niezależną od wykładnika B. Domyślna kara wynosi 0 i zachowuje dotychczasowe sortowanie. Opcja środowiskowa przyjmuje liczby 0–64.

Dla dodatniej kary P sortujemy dopuszczalne malejące ogniwa według długości kandydata w bitach powiększonej o koszt. Dla największego czynnika pierwszego liczby klas ≤5 koszt wynosi 0. Dla 7 jest to P/4 zaokrąglone w górę, dla 11–17 połowa P zaokrąglona w górę, a od 19 pełne P. Przy remisie decydują dokładna wartość kandydata i indeks z oryginalnej kolejności zadań. Kroki bez zmniejszenia liczby pozostają na końcu jako możliwość awaryjna MPI. Reguła nie odrzuca kandydatów i nie zmienia matematycznych warunków dowodu.

W lokalnej kompilacji każdy proces obliczeniowy używa jednego wątku PARI. `--verify-threads N` ustawia `CM_ECPP_VERIFY_THREADS=N` dla końcowego sprawdzenia `-c` oraz tyle samo wątków dla osobnego procesu GP po zakończeniu MPI. Program CM przywraca poprzedni limit po weryfikacji. W trybie szeregowym skrypt pomiarowy używa jednego wątku. Osobny skrypt `verify.py` pozwala mierzyć samą kontrolę na różnych liczbach wątków bez ponownego szukania łańcucha. Wymaga pełnego, zweryfikowanego katalogu próby z tej maszyny.

Poprawiono warunek q > (N^(1/4) + 1)^2 oraz sprawdzanie pierwszości końcowej liczby q. Pusty certyfikat jest błędny. Programy `ecpp` i `ecpp-mpi` zgłaszają błędny wynik `-c` kodem wyjścia. Samodzielny `ecpp-check` zwraca 0 tylko dla poprawnego pełnego dowodu CM lub PARI. Wcześniejsza wersja mogła zwracać 0 po błędzie.

### Porównanie przy tym samym B

Poniższy przykład wykonuje cztery próby w kolejności A, B, B, A. W powtórzeniu można zmienić liczbę procesów, zachowując siedem wątków obu kontroli. Każda seria wymaga nowej etykiety.

```sh
python3 -B lab/bench.py test12 --ranks 12 --verify-threads 7 --cases p1501 --profiles fixed24 ranked24 --repeat 2
python3 -B lab/report.py test12 > .cm-lab/logs/test12.csv
python3 -B lab/paired.py .cm-lab/logs/test12.csv --cases p1501 --ranks 12 --repeat 2 --baseline fixed24 --profile ranked24 --include-gp
python3 -B lab/verify.py .cm-lab/runs/test12/p1501-fixed24-1 --threads 1 7
```

### Długie próby i obserwacja

Seria `large.py` wykonuje po jednym pełnym przebiegu obu profili dla 3000 i 5000 cyfr, w odwrotnej kolejności między tymi liczbami. Wybiera profil o mniejszej sumie czasu CM i GP dla 5000 cyfr, a potem wykonuje jeden pełny dowód 10 000-cyfrowy. Po każdej próbie sprawdza dowód, eksport Primo i pliki stanu. Limit wątków sprawdzania jest o jeden mniejszy niż liczba procesów MPI. Każda próba ma własny katalog. Skrypt utrzymuje limit 12 000 cyfr na konwersje dziesiętne w tym procesie Pythona, limit 7 dni na uruchomienie CM i 24 godziny na GP. Dla długiego zadania pozostaw laptop otwarty i podłączony do zasilania. Narzędzie `caffeinate -s` działa na zasilaniu sieciowym przez czas uruchomionego polecenia.

```sh
caffeinate -s python3 -B lab/large.py duze-02 --ranks 12 --ranked ranked24
```

Opcja `--ranked ranked12` umożliwia porównanie łagodniejszej kary z `fixed24`. W innym terminalu można odczytać bieżący stan lub wskazać całą serię. W pierwszej fazie liczba kroków do końca jest nieznana. Kiedy faza druga się zacznie, znany jest już docelowy rozmiar łańcucha. Dopiero powstanie `result.json` potwierdza weryfikację CM i GP. `complete.json` w katalogu całej serii powstaje po dodatkowym audycie wszystkich pięciu wyników.

```sh
python3 -B lab/progress.py
python3 -B lab/progress.py duze-02
python3 -B lab/report.py duze-02 > .cm-lab/logs/duze-02.csv
python3 -B lab/report.py --by-size duze-02 > .cm-lab/logs/duze-02-rozmiary.csv
```

Opcja `--by-size` dzieli koszty według liczby cyfr bieżącego p na początku kroku. Przedziały obejmują po 1000 cyfr. Liczba prób i czas testów prawdopodobnej pierwszości (PRP) pochodzą z różnic kolejnych liczników zapisanych w `proof.cert1`. Koszt CPU znajdowania pierwiastków jest przypisany do tego samego kroku według numeru w `proof.cert2`, niezależnie od kolejności zakończenia zadań MPI. Raport sprawdza zgodność sum z wynikiem całego przebiegu. Wymaga pełnych prób od początku obu faz.

### Przerwanie i odzyskiwanie

Po zatrzymaniu procesu można odzyskać pojedynczą próbę. Oryginał zostaje na miejscu. Wartości parametrów, wejście i pliki wykonywalne muszą zgadzać się z `input.json`. Poniższe dwa polecenia dotyczą różnych sytuacji.

1. Jeżeli istnieje `cm-complete.json`, ale brakuje `result.json`, ponów wyłącznie GP. Program kontroluje skróty dowodów, plików stanu i weryfikatora.
2. Jeżeli CM nie zakończył pracy i są pełne rekordy w `proof.cert1`, uruchom `--resume` w nowej etykiecie. Skrypt odrzuca niekompletną końcówkę po ostatnim separatorze, sprawdza spójność łańcucha i indeksów drugiej fazy, a następnie kontroluje zachowanie odzyskanego prefiksu. Wynik wznowionej próby mierzy tylko ostatnie uruchomienie. Takiej próby nie wolno używać do porównań całkowitego czasu. Wznowienie pojedynczej próby nie kontynuuje samoczynnie kolejnych elementów serii.

```sh
python3 -B lab/retry_gp.py .cm-lab/runs/duze-02/p5000-ranked24-1
python3 -B lab/bench.py odzysk-01 --ranks 12 --verify-threads 11 --cases p5000 --profiles ranked24 --resume .cm-lab/runs/duze-02/p5000-ranked24-1
```

Dodatkowe testy można uruchomić przez `python3 -B lab/test_checkpoints.py` oraz `python3 -B lab/test_resume_mpi.py`. Drugi test uruchamia cztery procesy MPI lokalnie i symuluje przerwanie zapisu obu faz w katalogach tymczasowych.

### Cykle w pierwszej fazie

MPI dopuszcza czasem przejście do liczby tej samej długości lub o jeden bit dłuższej. Przy wyborze dyskryminantu CM odrzuca każde q równe bieżącej liczbie albo którejkolwiek wcześniejszej liczbie w łańcuchu. Porównuje dokładne wartości przed sortowaniem i testami PRP. Dla q mniejszego od dotychczasowego minimum wystarcza jedno porównanie. Jeśli w partii nie ma odpowiedniego kandydata, CM rozszerza poszukiwania. Ochrona działa niezależnie od ustawień MPI i kary za koszt pierwiastków.

Przy wznowieniu CM sprawdza ciągłość i powtórzenia także dla ostatniego q zapisanego w `proof.cert1`. W trybie `-2` robi to przed otwarciem plików wynikowych. Komunikat `Phase 1 cycle at link 69: q first seen at index 68, last acyclic prefix length 69` oznacza, że indeksy liczone są od zera i pierwsze 69 rekordów nie zawiera cyklu. Program kończy pracę z błędem i zachowuje pliki. Do odzyskania takiej próby służy kopia samych kompletnych rekordów pierwszej fazy sprzed powtórzenia w nowym katalogu. Nie należy przenosić starego `proof.cert2`, ponieważ po zmianie ścieżki numery zadań mogą oznaczać inne krzywe. Skrypt `bench.py --resume` nadal wymaga tej samej kompilacji i odrzuca uszkodzone ścieżki.

Krótki test `python3 -B lab/test_cycle_mpi.py` sprawdza samopętlę oraz powrót z większej liczby do mniejszej dla D = −3. Uruchamia cztery procesy na tym samym komputerze, sprawdza dowody w CM i GP oraz porównuje pola Primo. Testuje też odrzucenie zapętlonego pliku bez zmian na dysku.

Przypadek `p5432` to (10^5441 + 619) / 5394101173. W pierwotnej próbie po 68 ogniwach MPI wybierało na przemian dwie liczby 4607-cyfrowe dla D = −667. Pełny test dla tej liczby można powtórzyć w pustym katalogu serii. Polecenia nie wysyłają certyfikatu do FactorDB.

```sh
caffeinate -s python3 -B lab/bench.py cykl-01 --cases p5432 --profiles fixed24 --ranks 8 --verify-threads 7
python3 -B lab/report.py cykl-01
```

W [teście z 14 grudnia 2026](cycle-5432.csv) pierwsze 69 wierszy matematycznych (p, D, rząd, q) było identycznych z pierwotną próbą. Przy 70. przejściu nowa wersja pominęła powrót do indeksu 68 i wybrała D = −1 986 580. Długość spadła z 15 301 do 15 278 bitów. Ten sam wynik dało wznowienie z kopii pierwszych 69 wierszy. Pełny stary plik zawierający cykl został odrzucony bez zmian.

Nowy przebieg od zera zakończył się bez interwencji po 444 ogniwach. CM wraz z kontrolą potrzebował 4697,49 s, a osobny proces GP kolejnych 120,83 s. Łącznie to 1 godz. 20 min 18 s. Sprawdzono także powiązanie plików obu faz i eksport Primo. Jest to test poprawności. Wcześniejszy publiczny dowód liczy 445 ogniw, ponieważ do ominięcia cyklu wykorzystano wtedy krok wersji szeregowej. Oba dowody dotyczą tej samej liczby.
