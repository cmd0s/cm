# Równoległa praca obu faz ECPP na jednym komputerze

[`overlap.py`](overlap.py) uruchamia wyszukiwanie łańcucha (`-1`) i pozwala budować
krzywe dla już zapisanych ogniw (`-2`), gdy trwa jeszcze wyszukiwanie kolejnych.
To osobny eksperyment. Zwykły przebieg `bench.py` zachowuje kolejność faz.

## Krótka próba

Po [lokalnej kompilacji](README.md) uruchom polecenia z katalogu repozytorium.
Każda etykieta musi być nowa. Domyślna wersja to `.cm-lab/omc2`.
Ustawienie `CM_BENCH_BUILD=candidate` wybiera wcześniejszą kompilację w `.cm-lab/candidate`.

```sh
python3 -B lab/overlap_test.py
python3 -B lab/overlap.py proba-521
```

Testy protokołu korzystają z danych syntetycznych. Drugie polecenie uruchamia CM
dla 2^521 − 1, po jednym procesie na fazę, profil `fast20`, minimum 3 nowe
ogniwa na partię i jeden wątek weryfikacji. Na tak małym wejściu faza 1 może
się skończyć, zanim wystartuje pierwsza partia.

## Porównanie przy tym samym podziale procesów

```sh
CM_BENCH_BUILD=omc2 python3 -B lab/overlap.py kolejne-1279 --sequential \
    --case m1279 --down-ranks 3 --up-ranks 1 --batch 2
CM_BENCH_BUILD=omc2 python3 -B lab/overlap.py razem-1279 \
    --case m1279 --down-ranks 3 --up-ranks 1 --batch 2
```

Obie próby używają `fixed24` i tych samych trzech procesów MPI w fazie 1
(koordynator i dwóch pracowników) oraz jednego procesu w fazie 2.
`--sequential` czeka na zakończenie fazy 1 i uruchamia fazę 2 tylko raz.
Wersja z nakładaniem faz uruchamia pojedynczą partię po zgromadzeniu
co najmniej `--batch` nowych, kompletnych rekordów. Podczas pracy jednej
partii następne ogniwa czekają. Po zamknięciu fazy 1 ostatnia partia
obejmuje wszystkie brakujące ogniwa.

MPI uruchamia się wyłącznie na `localhost`. Suma `--down-ranks` i `--up-ranks`
może wynieść najwyżej 16, wliczając koordynatorów. `--verify-threads` określa
liczbę wątków obu kontroli po zakończeniu obliczeń (1–16). `--timeout`
obejmuje całą próbę wraz z audytem, domyślnie 1800 sekund, maksymalnie 7 dni.

## Kontrola plików

Każda próba tworzy `.cm-lab/overlap/ETYKIETA/`. Tylko proces fazy 1 zapisuje
`down/proof.cert1`. Nadzorca odczytuje rekordy zakończone dwiema nowymi liniami.
Niedopisany koniec może pominąć wyłącznie podczas pracy producenta. Po jego
zakończeniu wymaga pełnego pliku, zgodności głębokości z logiem i końcowego q
o najwyżej 64 bitach. Odrzuca zmieniony początek, niespójne przejścia i cykle.

Każde pośrednie `-2 -t` otrzymuje prywatną kopię ukończonej części fazy 1
oraz dotychczasowe rekordy fazy 2. Opcja `-t` pomija powtarzanie wstępnego
testu wejścia w tych tymczasowych obliczeniach. Przed przekazaniem kolejnej
partii nadzorca sprawdza poprzednie bajty obu plików i powiązanie wszystkich
zwróconych punktów z właściwymi ogniwami. Rekordy fazy 2 mogą być zapisane
w dowolnej kolejności. Ich kolejnych wersji nadzorca nie łączy przez
dopisywanie do aktywnego pliku. Przechowuje w pamięci ostatnią kompletną
wersję i pozostawia dzienniki `part-*.log`. Nie wznawia przerwanej próby.

Dopiero `final/` zawiera końcowy eksport. Sukces potwierdza `result.json`
z `verified=true` po `-2 -c`, osobnym `primecertisvalid` w GP, sprawdzeniu
łańcucha, punktów, pól Primo i skrótów plików. Obie kontrole pierwszości
korzystają z PARI. Program Primo nie jest uruchamiany.

## Jak czytać wynik

* Porównaj `chain_sha256`, konfigurację i skróty programów w obu plikach
  `result.json`. Ten sam łańcuch ułatwia ocenę kosztu równoległej pracy.
* `elapsed_s` mierzy czas od uruchomienia obliczeń do końca audytu.
  `wall_s` obejmuje obliczenia do końca CM, `gp_s` mierzy osobną kontrolę GP.
* `batches` podaje skumulowaną liczbę ogniw i czas każdej pośredniej partii.
  `overlap_s` szacuje wspólny czas działania procesów obu faz, także podczas
  rozruchu. Zysk oceniamy z różnicy czasów całkowitych. Rozruch kolejnych
  procesów, ponowne czytanie zapisanych ogniw i obciążenie CPU mogą go zniwelować.
* Do oceny wydajności powtórz serię w odwrotnej kolejności z nowymi etykietami.
  Osobno porównaj ze zwykłym `bench.py` wykorzystującym wszystkie dostępne
  procesy kolejno w obu fazach. Przy zmianie liczby procesów fazy 1 może
  zmienić się również łańcuch.
