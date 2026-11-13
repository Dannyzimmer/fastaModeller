import json
import os
from pathlib import Path

from PyQt6 import QtCore, QtGui, QtWidgets, uic
from PyQt6.QtCore import QStringListModel, Qt
from PyQt6.QtWidgets import (
    QComboBox,
    QDialog,
    QFileDialog,
    QLabel,
    QMainWindow,
    QMessageBox,
    QProgressDialog,
    QTableWidgetItem,
    QVBoxLayout,
)

from ..config.alphabets import DNA, PROTEIN, RNA, get_sequence_type
from ..config.loader import ConfigLoader
from ..errors import FastaModellerError
from .composition_editor import CompositionEditor
from .dialogs import AboutDialog, InsertFormDialog
from .session import SessionStore
from .worker import GenerationWorker

_UI_DIRECTORY = Path(__file__).parent / "ui"


class FastaModellerMainWindow(QMainWindow):
    def __init__(self):
        super().__init__()

        try:
            uic.loadUi(str(_UI_DIRECTORY / "app.ui"), self)
        except Exception as exc:  # pragma: no cover - only on broken resources
            QMessageBox.critical(self, "Startup Error", f"Could not load app.ui: {exc}")
            self.setup_ui_manually()

        self.sequences_data: dict[str, dict] = {}
        self.current_sequence: str | None = None
        self.output_directory: str | None = None
        self.current_config_file: str | None = None

        self.session = SessionStore()
        self.recent_files = self.session.recent_files
        self.recent_files_actions: list[QtGui.QAction] = []
        self.current_worker: GenerationWorker | None = None
        self.progress_dialog: QProgressDialog | None = None

        self.sequence_model = QStringListModel()
        self.sequence_list.setModel(self.sequence_model)
        self.sequence_list.setEditTriggers(
            QtWidgets.QAbstractItemView.EditTrigger.DoubleClicked
        )

        self.setup_molecule_editor()
        self.setup_connections()
        self.setup_initial_state()
        self.update_recent_files_menu()
        self.make_output_fields_editable()

    def setup_ui_manually(self):
        """Minimal fallback window when the .ui resource cannot be loaded."""
        self.setWindowTitle("fastaModeller")
        self.setMinimumSize(936, 764)
        central_widget = QtWidgets.QWidget()
        self.setCentralWidget(central_widget)
        layout = QVBoxLayout(central_widget)
        layout.addWidget(QLabel("Error: Could not load app.ui file"))

    def setup_molecule_editor(self):
        """Replace the fixed A/T/C/G widgets with a dynamic editor."""
        for widget_name in ("group_A", "group_T", "group_C", "group_G"):
            widget = getattr(self, widget_name, None)
            if widget is not None:
                widget.setVisible(False)

        self.molecule_combo = QComboBox()
        self.molecule_combo.addItem("DNA", DNA.name)
        self.molecule_combo.addItem("RNA", RNA.name)
        self.molecule_combo.addItem("Protein", PROTEIN.name)
        self.molecule_combo.currentIndexChanged.connect(self.on_molecule_changed)

        label = QLabel("Molecule")
        general_layout = self.group_general.layout()
        if general_layout is not None:
            general_layout.insertWidget(0, label)
            general_layout.insertWidget(1, self.molecule_combo)

        self.composition_editor = CompositionEditor()
        self.composition_editor.setMinimumHeight(220)
        self.composition_editor.changed.connect(self.on_composition_changed)
        self.composition_editor.set_sequence_type(DNA)
        self.composition_editor.set_composition(DNA.default_weights())
        proportion_layout = self.group_proportion.layout()
        if proportion_layout is not None:
            proportion_layout.addWidget(self.composition_editor)

    def current_sequence_type(self):
        return get_sequence_type(self.molecule_combo.currentData())

    def on_molecule_changed(self):
        sequence_type = self.current_sequence_type()
        self.composition_editor.set_sequence_type(sequence_type)
        default = sequence_type.default_weights()
        for data in self.sequences_data.values():
            data["proportion"] = dict(default)
        if self.current_sequence:
            self.composition_editor.set_composition(
                self.sequences_data[self.current_sequence]["proportion"]
            )
        else:
            self.composition_editor.set_composition(default)

    def on_composition_changed(self):
        if self.current_sequence and self.current_sequence in self.sequences_data:
            self.sequences_data[self.current_sequence]["proportion"] = (
                self.composition_editor.weights()
            )

    def setup_connections(self):
        """Configure all signal and slot connections"""
        try:
            # Main button connections
            self.btn_new_seq.clicked.connect(self.add_new_sequence)
            self.btn_rm_seq.clicked.connect(self.remove_sequence)
            self.btn_generate.clicked.connect(self.generate_files)
            
            # Output file connections
            self.pushButton_report.clicked.connect(lambda: self.select_output_file("report", "Text files (*.txt)"))
            self.pushButton_config_json.clicked.connect(lambda: self.select_output_file("config", "JSON files (*.json)"))
            self.pushButton_fasta.clicked.connect(lambda: self.select_output_file("fasta", "FASTA files (*.fasta *.fa)"))
            
            # Sequence list connections
            self.sequence_list.selectionModel().selectionChanged.connect(self.on_sequence_selection_changed)
            
            # Connection to handle sequence renaming
            self.sequence_model.dataChanged.connect(self.on_sequence_renamed)
            
            # Tab save button connections
            self.btn_random_generation_save.clicked.connect(self.save_random_generation_config)
            self.btn_insert_save.clicked.connect(self.save_insert_config)
            self.btn_rep_save.clicked.connect(self.save_repeat_config)
            
            # Insert and repeat table connections
            self.btn_new_insert.clicked.connect(self.add_new_insert)
            self.btn_rm_insert.clicked.connect(self.remove_insert)
            self.btn_new_repeat.clicked.connect(self.add_new_repeat)
            self.btn_rm_repeat.clicked.connect(self.remove_repeat)
            
            # Insert sequence dialog button connection
            self.btn_insert_open_sequence.clicked.connect(self.open_insert_sequence_dialog)
            
            # Table selection connections
            self.table_inserts.itemSelectionChanged.connect(self.on_insert_selection_changed)
            self.table_repeats.itemSelectionChanged.connect(self.on_repeat_selection_changed)
            
            # About menu connection
            self.actionAbout.triggered.connect(self.show_about_dialog)
            
            # Import Config menu connection
            self.actionImport_config.triggered.connect(self.import_config)
            
            # Recent Files menu connection
            self.actionRemove_recent_files.triggered.connect(self.clear_recent_files)
            
            # Connection to update max split when insert sequence changes
            self.lineEdit_insert_seq.textChanged.connect(self.update_insert_max_split_constraint)
            
            # Slider-spinbox connections (already in .ui but reinforcing them)
            self.setup_slider_spinbox_connections()
            
        except AttributeError as e:
            print(f"Warning: Could not connect some signals: {e}")
    
    def setup_slider_spinbox_connections(self):
        """Configurar conexiones entre sliders y spinboxes"""
        try:
            # Conexiones bidireccionales entre sliders y spinboxes
            slider_spinbox_pairs = [
                (self.horizontalSlider_generate, self.spinBox_generate),
                (self.horizontalSlider_max_len, self.spinBox_max_len),
                (self.horizontalSlider_min_len, self.spinBox_min_len),
                (self.horizontalSlider_insert_max_split, self.spinBox_insert_max_split),
                (self.horizontalSlider_insert_min_split, self.spinBox_insert_min_split),
                (self.horizontalSlider_insert_min_split_2, self.spinBox_insert_ave_gap),
                (self.horizontalSlider_insert_min_split_3, self.spinBox_insert_sd_gap),
                (self.horizontalSlider_max_reps, self.spinBox_max_reps),
                (self.horizontalSlider_min_reps, self.spinBox_min_reps),
            ]
            
            for slider, spinbox in slider_spinbox_pairs:
                slider.valueChanged.connect(spinbox.setValue)
                spinbox.valueChanged.connect(slider.setValue)
            
            # Configurar limitaciones de valores mínimos vs máximos
            self.setup_min_max_constraints()
        except AttributeError as e:
            print(f"Warning: Could not connect some signals: {e}")
                
    def make_output_fields_editable(self):
        """Hacer que los campos de salida sean editables"""
        try:
            self.lineEdit_report.setReadOnly(False)
            self.lineEdit_config_json.setReadOnly(False)
            self.lineEdit_fasta.setReadOnly(False)
        except AttributeError:
            pass
    
    def load_recent_files(self):
        self.session.load()
        self.recent_files = self.session.recent_files

    def save_recent_files(self):
        self.session.recent_files = self.recent_files
        self.session.save()

    def load_associated_paths(self, file_entry):
        self.lineEdit_report.setText(file_entry.get("report_path", ""))
        self.lineEdit_fasta.setText(file_entry.get("fasta_path", ""))
        self.lineEdit_config_json.setText(file_entry.get("config_json_path", ""))

    def add_to_recent_files(self, file_path):
        paths = {
            "report_path": self.lineEdit_report.text(),
            "fasta_path": self.lineEdit_fasta.text(),
            "config_json_path": self.lineEdit_config_json.text(),
        }
        timestamp = QtCore.QDateTime.currentDateTime().toString(Qt.DateFormat.ISODate)
        self.session.add(file_path, paths, timestamp)
        self.recent_files = self.session.recent_files
        self.update_recent_files_menu()
    
    def update_recent_files_menu(self):
        """Actualizar el menú de archivos recientes"""
        try:
            # Limpiar acciones anteriores
            for action in self.recent_files_actions:
                self.menuRecent_files.removeAction(action)
            self.recent_files_actions.clear()
            
            # Añadir nuevas acciones
            for i, file_entry in enumerate(self.recent_files):
                file_path = file_entry.get('config_path', '')
                if os.path.exists(file_path):
                    file_name = os.path.basename(file_path)
                    action_text = f"{i+1}. {file_name}"
                    
                    action = QtGui.QAction(action_text, self)
                    action.setToolTip(file_path)
                    action.triggered.connect(lambda checked, entry=file_entry: self.open_recent_file(entry))
                    
                    # Insertar antes de la acción "Remove recent files"
                    if hasattr(self, 'actionRemove_recent_files'):
                        self.menuRecent_files.insertAction(self.actionRemove_recent_files, action)
                    else:
                        self.menuRecent_files.addAction(action)
                    
                    self.recent_files_actions.append(action)
            
            # Añadir separador si hay archivos recientes
            if self.recent_files_actions and hasattr(self, 'actionRemove_recent_files'):
                separator = self.menuRecent_files.insertSeparator(self.actionRemove_recent_files)
                self.recent_files_actions.append(separator)
            
            # Habilitar/deshabilitar el menú según si hay archivos
            if hasattr(self, 'menuRecent_files'):
                self.menuRecent_files.setEnabled(len(self.recent_files) > 0)
                
        except AttributeError:
            pass
    
    def _read_config_file(self, file_path: str) -> dict:
        try:
            with open(file_path, encoding="utf-8") as file:
                raw = json.load(file)
        except json.JSONDecodeError as exc:
            raise FastaModellerError(
                f"Invalid JSON at line {exc.lineno}, column {exc.colno}: {exc.msg}"
            ) from exc
        except OSError as exc:
            raise FastaModellerError(f"Could not read '{file_path}': {exc}") from exc
        try:
            normalized = ConfigLoader(raw).load()
        except FastaModellerError as exc:
            raise FastaModellerError(f"Invalid configuration: {exc}") from exc
        return normalized.to_dict()

    def _confirm_replace(self) -> bool:
        if not self.sequences_data:
            return True
        reply = QMessageBox.question(
            self,
            "Replace Configuration",
            "This will replace the current configuration. Continue?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.Yes,
        )
        return reply == QMessageBox.StandardButton.Yes

    def open_recent_file(self, file_entry):
        file_path = file_entry.get("config_path", "")
        if not os.path.exists(file_path):
            QMessageBox.warning(self, "File Not Found", f"The file '{file_path}' no longer exists.")
            self.recent_files = [item for item in self.recent_files if item is not file_entry]
            self.save_recent_files()
            self.update_recent_files_menu()
            return

        try:
            config = self._read_config_file(file_path)
        except FastaModellerError as exc:
            QMessageBox.critical(self, "Import Error", str(exc))
            return

        if not self._confirm_replace():
            return

        self.load_config_into_gui(config)
        self.load_associated_paths(file_entry)
        self.output_directory = os.path.dirname(file_path)
        self.current_config_file = file_path
        self.add_to_recent_files(file_path)

    def clear_recent_files(self):
        reply = QMessageBox.question(
            self,
            "Clear Recent Files",
            "Are you sure you want to clear the recent files list?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No,
        )
        if reply == QMessageBox.StandardButton.Yes:
            self.session.clear()
            self.recent_files = self.session.recent_files
            self.update_recent_files_menu()
    
    def setup_min_max_constraints(self):
        """Configurar limitaciones entre valores mínimos y máximos"""
        try:
            # Configurar limitaciones para length (min_len vs max_len)
            self.horizontalSlider_max_len.valueChanged.connect(self.update_min_len_constraint)
            self.spinBox_max_len.valueChanged.connect(self.update_min_len_constraint)
            self.horizontalSlider_min_len.valueChanged.connect(self.validate_min_len_value)
            self.spinBox_min_len.valueChanged.connect(self.validate_min_len_value)
            
            # Configurar limitaciones para insert split (min_split vs max_split)
            self.horizontalSlider_insert_max_split.valueChanged.connect(self.update_min_split_constraint)
            self.spinBox_insert_max_split.valueChanged.connect(self.update_min_split_constraint)
            self.horizontalSlider_insert_min_split.valueChanged.connect(self.validate_min_split_value)
            self.spinBox_insert_min_split.valueChanged.connect(self.validate_min_split_value)
            
            # Configurar limitaciones para repeats (min_reps vs max_reps)
            self.horizontalSlider_max_reps.valueChanged.connect(self.update_min_reps_constraint)
            self.spinBox_max_reps.valueChanged.connect(self.update_min_reps_constraint)
            self.horizontalSlider_min_reps.valueChanged.connect(self.validate_min_reps_value)
            self.spinBox_min_reps.valueChanged.connect(self.validate_min_reps_value)
            
            # Inicializar la limitación de max split basada en la secuencia
            self.update_insert_max_split_constraint()
            
        except AttributeError:
            pass
    
    def update_min_len_constraint(self, max_value):
        """Actualizar el máximo permitido para min_len"""
        try:
            # Actualizar máximo del slider y spinbox de min_len
            self.horizontalSlider_min_len.setMaximum(max_value)
            self.spinBox_min_len.setMaximum(max_value)
            
            # Si el valor actual de min_len excede el nuevo máximo, ajustarlo
            if self.horizontalSlider_min_len.value() > max_value:
                self.horizontalSlider_min_len.setValue(max_value)
            if self.spinBox_min_len.value() > max_value:
                self.spinBox_min_len.setValue(max_value)
                
        except AttributeError:
            pass
    
    def validate_min_len_value(self, min_value):
        """Validar que min_len no exceda max_len"""
        try:
            max_value = self.horizontalSlider_max_len.value()
            if min_value > max_value:
                # Ajustar el valor al máximo permitido
                self.horizontalSlider_min_len.setValue(max_value)
                self.spinBox_min_len.setValue(max_value)
                
        except AttributeError:
            pass
    
    def update_min_split_constraint(self, max_value):
        """Actualizar el máximo permitido para min_split"""
        try:
            # Actualizar máximo del slider y spinbox de min_split
            self.horizontalSlider_insert_min_split.setMaximum(max_value)
            self.spinBox_insert_min_split.setMaximum(max_value)
            
            # Si el valor actual de min_split excede el nuevo máximo, ajustarlo
            if self.horizontalSlider_insert_min_split.value() > max_value:
                self.horizontalSlider_insert_min_split.setValue(max_value)
            if self.spinBox_insert_min_split.value() > max_value:
                self.spinBox_insert_min_split.setValue(max_value)
                
        except AttributeError:
            pass
    
    def validate_min_split_value(self, min_value):
        """Validar que min_split no exceda max_split"""
        try:
            max_value = self.horizontalSlider_insert_max_split.value()
            if min_value > max_value:
                # Ajustar el valor al máximo permitido
                self.horizontalSlider_insert_min_split.setValue(max_value)
                self.spinBox_insert_min_split.setValue(max_value)
                
        except AttributeError:
            pass
    
    def update_min_reps_constraint(self, max_value):
        """Actualizar el máximo permitido para min_reps"""
        try:
            # Actualizar máximo del slider y spinbox de min_reps
            self.horizontalSlider_min_reps.setMaximum(max_value)
            self.spinBox_min_reps.setMaximum(max_value)
            
            # Si el valor actual de min_reps excede el nuevo máximo, ajustarlo
            if self.horizontalSlider_min_reps.value() > max_value:
                self.horizontalSlider_min_reps.setValue(max_value)
            if self.spinBox_min_reps.value() > max_value:
                self.spinBox_min_reps.setValue(max_value)
                
        except AttributeError:
            pass
    
    def validate_min_reps_value(self, min_value):
        """Validar que min_reps no exceda max_reps"""
        try:
            max_value = self.horizontalSlider_max_reps.value()
            if min_value > max_value:
                # Ajustar el valor al máximo permitido
                self.horizontalSlider_min_reps.setValue(max_value)
                self.spinBox_min_reps.setValue(max_value)
                
        except AttributeError:
            pass
    
    def update_insert_max_split_constraint(self):
        """Actualizar el máximo permitido para max_split basado en la longitud de la secuencia"""
        try:
            sequence_text = self.lineEdit_insert_seq.text().strip()
            if sequence_text:
                max_split_value = max(0, len(sequence_text) - 2)
            else:
                max_split_value = 0
            
            # Actualizar máximo del slider y spinbox de max_split
            self.horizontalSlider_insert_max_split.setMaximum(max_split_value)
            self.spinBox_insert_max_split.setMaximum(max_split_value)
            
            # Si el valor actual excede el nuevo máximo, ajustarlo
            if self.horizontalSlider_insert_max_split.value() > max_split_value:
                self.horizontalSlider_insert_max_split.setValue(max_split_value)
            if self.spinBox_insert_max_split.value() > max_split_value:
                self.spinBox_insert_max_split.setValue(max_split_value)
            
            # También actualizar la limitación de min_split
            self.update_min_split_constraint(self.horizontalSlider_insert_max_split.value())
                
        except AttributeError:
            pass
    
    def setup_initial_state(self):
        """Configurar el estado inicial de la interfaz"""
        # Desactivar grupo de configuración de batch inicialmente
        try:
            self.group_configuration.setEnabled(False)
            
            # Desactivar grupos de edición de inserts y repeats inicialmente
            self.group_insert_edit.setEnabled(False)
            self.group_repeat_edit.setEnabled(False)
            
            # Configurar tablas
            self.setup_tables()
            
            # Valores por defecto
            self.set_default_values()
            
        except AttributeError:
            pass
    
    def setup_tables(self):
        """Configurar las tablas de inserts y repeats"""
        try:
            # Configurar tabla de inserts
            self.table_inserts.setColumnCount(1)
            self.table_inserts.setHorizontalHeaderLabels(["Sequence"])
            # Hacer que el encabezado ocupe toda la anchura
            self.table_inserts.horizontalHeader().setStretchLastSection(True)
            # Hacer items no editables
            self.table_inserts.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
            
            # Configurar tabla de repeats
            self.table_repeats.setColumnCount(1)
            self.table_repeats.setHorizontalHeaderLabels(["Pattern"])
            # Hacer que el encabezado ocupe toda la anchura
            self.table_repeats.horizontalHeader().setStretchLastSection(True)
            # Hacer items no editables
            self.table_repeats.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
            
        except AttributeError:
            pass
    
    def set_default_values(self):
        """Establecer valores por defecto"""
        try:
            # Valores por defecto generales
            self.spinBox_id_padding.setValue(4)
            self.spinBox_seq_wrap.setMinimum(0)
            self.spinBox_seq_wrap.setValue(70)
            
            self.composition_editor.set_composition(
                self.current_sequence_type().default_weights()
            )

        except AttributeError:
            pass
    
    def add_new_sequence(self):
        """Añadir nueva secuencia a la lista"""
        try:
            base_id = self.lineEdit_base_id.text().strip()
            if not base_id:
                QMessageBox.warning(self, "Warning", "Please enter a Base ID")
                return
            
            if base_id in self.sequences_data:
                QMessageBox.warning(self, "Warning", "Base ID already exists")
                return
            
            # Crear nueva entrada de datos
            self.sequences_data[base_id] = {
                "base_id": base_id,
                "generate": 0,
                "max_len": 1000,
                "min_len": 500,
                "proportion": dict(self.current_sequence_type().default_weights()),
                "repeats": [],
                "inserts": [],
            }
            
            # Añadir al modelo
            current_list = self.sequence_model.stringList()
            current_list.append(base_id)
            self.sequence_model.setStringList(current_list)
            
            # Limpiar el campo de entrada
            self.lineEdit_base_id.clear()
            
            # Seleccionar el nuevo item
            last_index = self.sequence_model.index(len(current_list) - 1)
            self.sequence_list.setCurrentIndex(last_index)
            
        except AttributeError:
            pass
    
    def remove_sequence(self):
        """Eliminar secuencia seleccionada"""
        try:
            current_index = self.sequence_list.currentIndex()
            if not current_index.isValid():
                return
            
            base_id = self.sequence_model.data(current_index, Qt.ItemDataRole.DisplayRole)
            
            # Confirmar eliminación
            reply = QMessageBox.question(self, "Confirm", f"Remove sequence '{base_id}'?")
            if reply == QMessageBox.StandardButton.Yes:
                # Eliminar de datos
                if base_id in self.sequences_data:
                    del self.sequences_data[base_id]
                
                # Eliminar del modelo
                current_list = self.sequence_model.stringList()
                if base_id in current_list:
                    current_list.remove(base_id)
                self.sequence_model.setStringList(current_list)
                
                # Resetear selección
                self.current_sequence = None
                self.group_configuration.setEnabled(False)
                
        except AttributeError:
            pass
    
    def on_sequence_selection_changed(self, selected, deselected):
        """Manejar cambio de selección en la lista de secuencias"""
        try:
            current_index = self.sequence_list.currentIndex()
            if current_index.isValid():
                base_id = self.sequence_model.data(current_index, Qt.ItemDataRole.DisplayRole)
                self.current_sequence = base_id
                self.group_configuration.setEnabled(True)
                self.load_sequence_config(base_id)
            else:
                self.current_sequence = None
                self.group_configuration.setEnabled(False)
                # Desactivar también los grupos de edición
                self.group_insert_edit.setEnabled(False)
                self.group_repeat_edit.setEnabled(False)
                
        except AttributeError:
            pass
    
    def on_sequence_renamed(self, top_left, bottom_right, roles):
        """Manejar renombrado de secuencias en el QListView"""
        try:
            if Qt.ItemDataRole.DisplayRole in roles:
                # Obtener el nuevo nombre
                new_name = self.sequence_model.data(top_left, Qt.ItemDataRole.DisplayRole)
                row = top_left.row()
                
                # Obtener la lista actual para encontrar el nombre anterior
                current_list = self.sequence_model.stringList()
                if row < len(current_list):
                    # Buscar el nombre anterior en sequences_data
                    old_names = list(self.sequences_data.keys())
                    if row < len(old_names):
                        old_name = old_names[row]
                        
                        # Verificar que el nuevo nombre no exista ya
                        if new_name != old_name and new_name not in self.sequences_data:
                            renamed = {}
                            for key, value in self.sequences_data.items():
                                if key == old_name:
                                    value["base_id"] = new_name
                                    renamed[new_name] = value
                                else:
                                    renamed[key] = value
                            self.sequences_data = renamed
                            if self.current_sequence == old_name:
                                self.current_sequence = new_name
                        
                        elif new_name != old_name and new_name in self.sequences_data:
                            # El nombre ya existe, revertir el cambio
                            QMessageBox.warning(self, "Warning", "Base ID already exists")
                            current_list = self.sequence_model.stringList()
                            current_list[row] = old_name
                            self.sequence_model.setStringList(current_list)
                            
        except (AttributeError, IndexError, KeyError):
            pass
    
    def load_sequence_config(self, base_id):
        """Cargar configuración de una secuencia específica"""
        if base_id not in self.sequences_data:
            return
        
        data = self.sequences_data[base_id]
        
        try:
            # Cargar configuración de generación aleatoria
            self.spinBox_generate.setValue(data.get("generate", 0))
            self.spinBox_max_len.setValue(data.get("max_len", 1000))
            self.spinBox_min_len.setValue(data.get("min_len", 500))
            
            # Cargar composición y tablas
            self.composition_editor.set_composition(
                data.get("proportion", self.current_sequence_type().default_weights())
            )
            self.load_inserts_table(data.get("inserts", []))
            self.load_repeats_table(data.get("repeats", []))

        except AttributeError:
            pass
    
    def load_inserts_table(self, inserts):
        """Cargar datos en la tabla de inserts"""
        try:
            self.table_inserts.setRowCount(len(inserts))
            for i, insert in enumerate(inserts):
                item = QTableWidgetItem(insert.get("sequence", ""))
                self.table_inserts.setItem(i, 0, item)
        except AttributeError:
            pass
    
    def load_repeats_table(self, repeats):
        """Cargar datos en la tabla de repeats"""
        try:
            self.table_repeats.setRowCount(len(repeats))
            for i, repeat in enumerate(repeats):
                item = QTableWidgetItem(repeat.get("pattern", ""))
                self.table_repeats.setItem(i, 0, item)
        except AttributeError:
            pass
    
    def save_random_generation_config(self):
        """Guardar configuración de generación aleatoria"""
        if not self.current_sequence:
            return
        
        try:
            data = self.sequences_data[self.current_sequence]
            data["generate"] = self.spinBox_generate.value()
            data["max_len"] = self.spinBox_max_len.value()
            data["min_len"] = self.spinBox_min_len.value()
            
            QMessageBox.information(self, "Success", "Random generation configuration saved")
            
        except (AttributeError, KeyError):
            pass
    
    def add_new_insert(self):
        """Añadir nuevo insert"""
        if not self.current_sequence:
            return
        
        try:
            # Crear nuevo insert con valores por defecto
            new_insert = {
                "total": 0,
                "max_split": 0,
                "min_split": 0,
                "ave_gap": 0,
                "sd_gap": 0,
                "mutation_rate": 0.0,
                "sequence": ""
            }
            
            data = self.sequences_data[self.current_sequence]
            data["inserts"].append(new_insert)
            
            # Recargar tabla
            self.load_inserts_table(data["inserts"])
            
            # Seleccionar el nuevo item
            last_row = self.table_inserts.rowCount() - 1
            self.table_inserts.selectRow(last_row)
            
        except (AttributeError, KeyError):
            pass
    
    def remove_insert(self):
        """Eliminar insert seleccionado"""
        if not self.current_sequence:
            return
        
        try:
            current_row = self.table_inserts.currentRow()
            if current_row < 0:
                return
            
            data = self.sequences_data[self.current_sequence]
            if current_row < len(data["inserts"]):
                del data["inserts"][current_row]
                self.load_inserts_table(data["inserts"])
                
        except (AttributeError, KeyError, IndexError):
            pass
    
    def add_new_repeat(self):
        """Añadir nuevo repeat"""
        if not self.current_sequence:
            return
        
        try:
            # Crear nuevo repeat con valores por defecto
            new_repeat = {
                "likelihood": 0.0,
                "pattern": "",
                "pattern_max_reps": 1,
                "pattern_min_reps": 1
            }
            
            data = self.sequences_data[self.current_sequence]
            data["repeats"].append(new_repeat)
            
            # Recargar tabla
            self.load_repeats_table(data["repeats"])
            
            # Seleccionar el nuevo item
            last_row = self.table_repeats.rowCount() - 1
            self.table_repeats.selectRow(last_row)
            
        except (AttributeError, KeyError):
            pass
    
    def remove_repeat(self):
        """Eliminar repeat seleccionado"""
        if not self.current_sequence:
            return
        
        try:
            current_row = self.table_repeats.currentRow()
            if current_row < 0:
                return
            
            data = self.sequences_data[self.current_sequence]
            if current_row < len(data["repeats"]):
                del data["repeats"][current_row]
                self.load_repeats_table(data["repeats"])
                
        except (AttributeError, KeyError, IndexError):
            pass
    
    def on_insert_selection_changed(self):
        """Manejar cambio de selección en tabla de inserts"""
        if not self.current_sequence:
            return
        
        try:
            current_row = self.table_inserts.currentRow()
            if current_row < 0:
                # No hay selección, desactivar grupo de edición
                self.group_insert_edit.setEnabled(False)
                return
            
            # Hay selección, activar grupo de edición
            self.group_insert_edit.setEnabled(True)
            
            data = self.sequences_data[self.current_sequence]
            if current_row < len(data["inserts"]):
                insert = data["inserts"][current_row]
                
                # Cargar valores en los widgets de edición
                self.lineEdit_insert_seq.setText(insert.get("sequence", ""))
                self.spinBox_insert_total.setValue(insert.get("total", 0))
                self.spinBox_insert_max_split.setValue(insert.get("max_split", 0))
                self.spinBox_insert_min_split.setValue(insert.get("min_split", 0))
                self.spinBox_insert_ave_gap.setValue(insert.get("ave_gap", 0))
                self.spinBox_insert_sd_gap.setValue(insert.get("sd_gap", 0))
                self.doubleSpinBox_insert_mut_rate.setValue(insert.get("mutation_rate", 0.0))
                
        except (AttributeError, KeyError, IndexError):
            pass
    
    def on_repeat_selection_changed(self):
        """Manejar cambio de selección en tabla de repeats"""
        if not self.current_sequence:
            return
        
        try:
            current_row = self.table_repeats.currentRow()
            if current_row < 0:
                # No hay selección, desactivar grupo de edición
                self.group_repeat_edit.setEnabled(False)
                return
            
            # Hay selección, activar grupo de edición
            self.group_repeat_edit.setEnabled(True)
            
            data = self.sequences_data[self.current_sequence]
            if current_row < len(data["repeats"]):
                repeat = data["repeats"][current_row]
                
                # Cargar valores en los widgets de edición
                self.lineEdit_pattern.setText(repeat.get("pattern", ""))
                self.doubleSpinBox_likelihood.setValue(repeat.get("likelihood", 0.0))
                self.spinBox_max_reps.setValue(repeat.get("pattern_max_reps", 1))
                self.spinBox_min_reps.setValue(repeat.get("pattern_min_reps", 1))
                
        except (AttributeError, KeyError, IndexError):
            pass
    
    def save_insert_config(self):
        """Guardar configuración de insert"""
        if not self.current_sequence:
            return
        
        try:
            current_row = self.table_inserts.currentRow()
            if current_row < 0:
                QMessageBox.warning(self, "Warning", "Please select an insert to save")
                return
            
            data = self.sequences_data[self.current_sequence]
            if current_row < len(data["inserts"]):
                insert = data["inserts"][current_row]
                
                # Actualizar valores
                insert["sequence"] = self.lineEdit_insert_seq.text()
                insert["total"] = self.spinBox_insert_total.value()
                insert["max_split"] = self.spinBox_insert_max_split.value()
                insert["min_split"] = self.spinBox_insert_min_split.value()
                insert["ave_gap"] = self.spinBox_insert_ave_gap.value()
                insert["sd_gap"] = self.spinBox_insert_sd_gap.value()
                insert["mutation_rate"] = self.doubleSpinBox_insert_mut_rate.value()
                
                # Actualizar tabla
                self.load_inserts_table(data["inserts"])
                self.table_inserts.selectRow(current_row)
                
                QMessageBox.information(self, "Success", "Insert configuration saved")
                
        except (AttributeError, KeyError, IndexError):
            pass
    
    def save_repeat_config(self):
        """Guardar configuración de repeat"""
        if not self.current_sequence:
            return
        
        try:
            current_row = self.table_repeats.currentRow()
            if current_row < 0:
                QMessageBox.warning(self, "Warning", "Please select a repeat to save")
                return
            
            data = self.sequences_data[self.current_sequence]
            if current_row < len(data["repeats"]):
                repeat = data["repeats"][current_row]
                
                # Actualizar valores
                repeat["pattern"] = self.lineEdit_pattern.text()
                repeat["likelihood"] = self.doubleSpinBox_likelihood.value()
                repeat["pattern_max_reps"] = self.spinBox_max_reps.value()
                repeat["pattern_min_reps"] = self.spinBox_min_reps.value()
                
                # Actualizar tabla
                self.load_repeats_table(data["repeats"])
                self.table_repeats.selectRow(current_row)
                
                QMessageBox.information(self, "Success", "Repeat configuration saved")
                
        except (AttributeError, KeyError, IndexError):
            pass
    
    def open_insert_sequence_dialog(self):
        """Abrir diálogo para insertar secuencia"""
        try:
            current_text = self.lineEdit_insert_seq.text()
            dialog = InsertFormDialog(current_text, self)
            
            if dialog.exec() == QDialog.DialogCode.Accepted:
                new_text = dialog.get_text()
                self.lineEdit_insert_seq.setText(new_text)
                
        except AttributeError:
            pass
    
    def select_output_file(self, file_type, file_filter):
        """Select output file and update associated paths"""
        default_names = {
            "report": "report.txt",
            "config": "config.json",
            "fasta": "generated.fasta"
        }
        
        # Determine initial directory
        initial_dir = self.output_directory or os.path.expanduser("~")
        initial_path = os.path.join(initial_dir, default_names.get(file_type, "output"))
        
        file_path, _ = QFileDialog.getSaveFileName(
            self, f"Save {file_type.title()} File", initial_path, file_filter
        )
        
        if file_path:
            # Update output directory
            self.output_directory = os.path.dirname(file_path)
            
            # Update corresponding widget
            try:
                if file_type == "report":
                    self.lineEdit_report.setText(file_path)
                elif file_type == "config":
                    self.lineEdit_config_json.setText(file_path)
                elif file_type == "fasta":
                    self.lineEdit_fasta.setText(file_path)
            except AttributeError:
                pass
            
    def update_current_file_paths(self):
        if not self.current_config_file:
            return
        self.session.update_paths(
            self.current_config_file,
            {
                "report_path": self.lineEdit_report.text(),
                "fasta_path": self.lineEdit_fasta.text(),
                "config_json_path": self.lineEdit_config_json.text(),
            },
        )
        self.recent_files = self.session.recent_files
    
    def generate_files(self):
        """Build, validate and generate the requested outputs."""
        if self.current_worker is not None and self.current_worker.isRunning():
            QMessageBox.information(self, "Generation", "A generation is already running.")
            return

        try:
            config_dict = self.build_config()
            config = ConfigLoader(config_dict).load()
        except FastaModellerError as exc:
            QMessageBox.critical(self, "Configuration Error", str(exc))
            return

        fasta_path = self.lineEdit_fasta.text().strip() or None
        report_path = self.lineEdit_report.text().strip() or None
        config_path = self.lineEdit_config_json.text().strip() or None

        if self.radioButton_only_report.isChecked():
            config_path = None
            fasta_path = None
        elif self.radioButton_only_json.isChecked():
            report_path = None
            fasta_path = None

        if not any([fasta_path, report_path, config_path]):
            QMessageBox.warning(self, "Warning", "Please select at least one output file")
            return

        paths = {
            "fasta_path": Path(fasta_path) if fasta_path else None,
            "report_path": Path(report_path) if report_path else None,
            "config_path": Path(config_path) if config_path else None,
        }

        self.current_worker = GenerationWorker(config, **paths, parent=self)
        self.current_worker.succeeded.connect(self.on_generation_succeeded)
        self.current_worker.failed.connect(self.on_generation_failed)
        self.current_worker.finished.connect(self.on_generation_finished)
        self.current_worker.progress_changed.connect(self.on_generation_progress)

        generating = config_path is None or fasta_path is not None or report_path is not None
        if generating:
            self.progress_dialog = QProgressDialog(
                "Generating sequences...", None, 0, max(1, config.total_sequences), self
            )
            self.progress_dialog.setWindowTitle("Generating")
            self.progress_dialog.setWindowModality(Qt.WindowModality.WindowModal)
            self.progress_dialog.setMinimumDuration(0)
            self.progress_dialog.setValue(0)

        self.btn_generate.setEnabled(False)
        self.current_worker.start()

    def on_generation_progress(self, done: int, total: int) -> None:
        if self.progress_dialog is not None:
            self.progress_dialog.setMaximum(max(1, total))
            self.progress_dialog.setValue(done)

    def on_generation_succeeded(self, result) -> None:
        if self.current_config_file:
            self.update_current_file_paths()
        seed_text = f" (seed {result.seed})" if result is not None else ""
        QMessageBox.information(self, "Success", f"Files generated successfully{seed_text}.")

    def on_generation_failed(self, message: str) -> None:
        QMessageBox.critical(self, "Generation Error", message)

    def on_generation_finished(self) -> None:
        if self.progress_dialog is not None:
            self.progress_dialog.close()
            self.progress_dialog = None
        self.btn_generate.setEnabled(True)
        self.current_worker = None

    def _sync_current_batch(self) -> None:
        if not self.current_sequence or self.current_sequence not in self.sequences_data:
            return
        data = self.sequences_data[self.current_sequence]
        data["generate"] = self.spinBox_generate.value()
        data["max_len"] = self.spinBox_max_len.value()
        data["min_len"] = self.spinBox_min_len.value()
        data["proportion"] = self.composition_editor.weights()

        insert_row = self.table_inserts.currentRow()
        if 0 <= insert_row < len(data.get("inserts", [])):
            insert = data["inserts"][insert_row]
            insert.update(
                {
                    "sequence": self.lineEdit_insert_seq.text(),
                    "total": self.spinBox_insert_total.value(),
                    "max_split": self.spinBox_insert_max_split.value(),
                    "min_split": self.spinBox_insert_min_split.value(),
                    "ave_gap": self.spinBox_insert_ave_gap.value(),
                    "sd_gap": self.spinBox_insert_sd_gap.value(),
                    "mutation_rate": self.doubleSpinBox_insert_mut_rate.value(),
                }
            )

        repeat_row = self.table_repeats.currentRow()
        if 0 <= repeat_row < len(data.get("repeats", [])):
            repeat = data["repeats"][repeat_row]
            repeat.update(
                {
                    "pattern": self.lineEdit_pattern.text(),
                    "likelihood": self.doubleSpinBox_likelihood.value(),
                    "pattern_max_reps": self.spinBox_max_reps.value(),
                    "pattern_min_reps": self.spinBox_min_reps.value(),
                }
            )

    def build_config(self) -> dict:
        """Build the JSON-compatible configuration from the current GUI state."""
        self._sync_current_batch()

        sequence_type = self.current_sequence_type()
        config = {
            "molecule": sequence_type.name,
            "id_padding": self.spinBox_id_padding.value(),
            "seq_wrap": self.spinBox_seq_wrap.value() or False,
            "seed": False,
            "sequences": [],
        }

        if self.group_seed.isChecked():
            seed_text = self.lineEdit_seed.text().strip()
            if seed_text:
                try:
                    config["seed"] = int(seed_text)
                except ValueError as exc:
                    raise FastaModellerError("The seed must be an integer") from exc

        for base_id, seq_data in self.sequences_data.items():
            config["sequences"].append(
                {
                    "base_id": base_id,
                    "generate": seq_data.get("generate", 0),
                    "max_len": seq_data.get("max_len", 1000),
                    "min_len": seq_data.get("min_len", 500),
                    "proportion": dict(seq_data.get("proportion", {})),
                    "repeats": [dict(item) for item in seq_data.get("repeats", [])],
                    "inserts": [dict(item) for item in seq_data.get("inserts", [])],
                }
            )
        return config
    
    def show_about_dialog(self):
        """Mostrar diálogo About"""
        dialog = AboutDialog(self)
        dialog.exec()
    
    def import_config(self):
        """Import a JSON configuration file into the GUI."""
        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "Import Configuration",
            os.path.expanduser("~"),
            "JSON files (*.json);;All files (*.*)",
        )
        if not file_path:
            return

        try:
            config = self._read_config_file(file_path)
        except FastaModellerError as exc:
            QMessageBox.critical(self, "Import Error", str(exc))
            return

        if not self._confirm_replace():
            return

        self.load_config_into_gui(config)
        self.output_directory = os.path.dirname(file_path)
        self.current_config_file = file_path
        self.add_to_recent_files(file_path)
        QMessageBox.information(
            self, "Import Successful", "Configuration imported successfully!"
        )
    
    def load_config_into_gui(self, config: dict) -> None:
        """Load a JSON-compatible configuration into the widgets."""
        self.clear_current_data()
        config = ConfigLoader(config).load().to_dict()

        molecule = str(config.get("molecule", "dna")).lower()
        index = self.molecule_combo.findData(molecule)
        if index >= 0:
            self.molecule_combo.setCurrentIndex(index)
        sequence_type = self.current_sequence_type()
        self.composition_editor.set_sequence_type(sequence_type)

        self.spinBox_id_padding.setValue(config.get("id_padding", 4))
        wrap = config.get("seq_wrap", 70)
        self.spinBox_seq_wrap.setValue(int(wrap) if wrap not in (False, None) else 0)

        seed = config.get("seed", False)
        if seed is not None and seed is not False and str(seed).strip():
            self.group_seed.setChecked(True)
            self.lineEdit_seed.setText(str(seed))
        else:
            self.group_seed.setChecked(False)
            self.lineEdit_seed.clear()

        sequence_list = []
        for seq_config in config["sequences"]:
            base_id = seq_config["base_id"]
            sequence_list.append(base_id)
            self.sequences_data[base_id] = {
                "base_id": base_id,
                "generate": seq_config.get("generate", 0),
                "max_len": seq_config.get("max_len", 1000),
                "min_len": seq_config.get("min_len", 500),
                "proportion": dict(
                    seq_config.get("proportion") or sequence_type.default_weights()
                ),
                "repeats": [dict(item) for item in seq_config.get("repeats", [])],
                "inserts": [dict(item) for item in seq_config.get("inserts", [])],
            }

        self.sequence_model.setStringList(sequence_list)
        if sequence_list:
            self.sequence_list.setCurrentIndex(self.sequence_model.index(0))
        else:
            self.composition_editor.set_composition(sequence_type.default_weights())
    
    def clear_current_data(self):
        """Limpiar todos los datos actuales de la GUI"""
        try:
            # Limpiar datos de secuencias
            self.sequences_data.clear()
            self.current_sequence = None
            
            # Limpiar modelo de lista
            self.sequence_model.setStringList([])
            
            # Desactivar grupo de configuración
            self.group_configuration.setEnabled(False)
            
            # Limpiar tablas
            self.table_inserts.setRowCount(0)
            self.table_repeats.setRowCount(0)
            
            # Desactivar grupos de edición
            self.group_insert_edit.setEnabled(False)
            self.group_repeat_edit.setEnabled(False)
            
            # Resetear valores de edición
            self.lineEdit_insert_seq.clear()
            self.spinBox_insert_total.setValue(0)
            self.spinBox_insert_max_split.setValue(0)
            self.spinBox_insert_min_split.setValue(0)
            self.spinBox_insert_ave_gap.setValue(0)
            self.spinBox_insert_sd_gap.setValue(0)
            self.doubleSpinBox_insert_mut_rate.setValue(0.0)
            
            self.lineEdit_pattern.clear()
            self.doubleSpinBox_likelihood.setValue(0.0)
            self.spinBox_max_reps.setValue(1)
            self.spinBox_min_reps.setValue(1)
            
            # Resetear valores de generación aleatoria
            self.spinBox_generate.setValue(0)
            self.spinBox_max_len.setValue(1000)
            self.spinBox_min_len.setValue(500)

            self.composition_editor.set_composition(
                self.current_sequence_type().default_weights()
            )

        except AttributeError:
            pass