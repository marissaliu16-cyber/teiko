PYTHON ?= python
PORT   ?= 8501

.PHONY: setup pipeline dashboard clean

setup:
	$(PYTHON) -m pip install --upgrade pip
	$(PYTHON) -m pip install -r requirements.txt

pipeline:
	$(PYTHON) run_pipeline.py

dashboard:
	@test -f cell_counts.db || $(PYTHON) load_data.py
	$(PYTHON) -m streamlit run dashboard.py --server.port $(PORT) --server.address 0.0.0.0 --server.headless true

clean:
	rm -rf cell_counts.db outputs __pycache__ loblaw/__pycache__
